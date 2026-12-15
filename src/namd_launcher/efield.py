"""Optional stage -- static slab bias: field-polarized KS states on a fixed trajectory.

This is a **future-testing capability**, not part of the production DAG. A
campaign with no ``external_field:`` block never reaches any code here and
behaves exactly as it always has.

What it does: take the nuclear trajectory that has already been sliced into
``snapshots/001..NNN/``, and prepare a second (third, fourth) set of
single-point SCFs in which the *same* geometries are recomputed under a static
electric field applied along an explicitly declared vacuum axis, using VASP's
``EFIELD`` + ``LDIPOL`` + ``IDIPOL`` sawtooth dipole correction. The geometries
are reused verbatim; no biased AIMD is generated (that is explicitly out of
scope and is refused). Every other electronic-structure setting is inherited
from the parent ``snapshots/INCAR`` so that the field is the only difference
between branches::

    efield/
      B_field_minus/   EFIELD = -E
      B_field_zero/    EFIELD =  0      (dipole-corrected control)
      B_field_plus/    EFIELD = +E

**The launcher does not decide which sign drives electrons toward the
acceptor.** ``plus`` and ``minus`` name the sign of the VASP ``EFIELD`` tag and
nothing more. ``inamd efield locpot`` prepares the planar-averaged
electrostatic potential so the user can establish the physical direction
themselves; until they record that in
``external_field.sign_convention_verified`` the audit refuses to report PASS.

See ``docs/external_fields.md``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

from ._compat import parse_incar, render_job, update_incar, write_job
from ._locpot import (
    axis_index,
    planar_average,
    plot_planar_average,
    potential_profile,
    read_locpot,
    vacuum_window,
    write_planar_average,
)
from ._run import submit
from ._stage import rollup_status, write_audit, write_manifest
from ._template import fortran_bool
from ._xdatcar import read_poscar
from .cli import _json, register
from .config import FIELD_BRANCHES, Campaign, load_campaign, load_profile
from .errors import SafetyError
from .state import StateStore

STAGE = "efield"

#: Sign applied to the configured magnitude for each branch.
BRANCH_SIGN = {"minus": -1.0, "zero": 0.0, "plus": +1.0}

#: 1 eV/Angstrom = 1 V/Angstrom = 1e10 V/m.
VOLT_PER_METRE_PER_EV_PER_ANGSTROM = 1.0e10

_SIGN_NOTE = (
    "'plus' / 'minus' name the sign of the VASP EFIELD tag only. Which sign drives electrons toward the "
    "acceptor is NOT determined by this launcher -- verify it from the planar-averaged LOCPOT "
    "(inamd efield locpot) and record the result in external_field.sign_convention_verified."
)


# --------------------------------------------------------------------------- #
# small helpers
# --------------------------------------------------------------------------- #
def branch_efield(branch: str, magnitude: float) -> float:
    """Signed ``EFIELD`` value (eV/Angstrom) for one branch."""

    if branch not in BRANCH_SIGN:
        raise SafetyError(f"unknown field branch {branch!r}; expected one of {FIELD_BRANCHES}")
    return BRANCH_SIGN[branch] * float(magnitude)


def format_efield(value: float) -> str:
    """``+0.010`` / ``0.000`` / ``-0.010`` -- always an explicit sign, never '+0.000'.

    A biased branch is never displayed as ``0.000``: a field too small for three
    decimals falls back to scientific notation rather than reading as the
    zero-field control.
    """

    if value == 0.0:
        return "0.000"
    text = f"{value:+.3f}"
    if float(text) == 0.0:
        return f"{value:+.3e}"
    return text


def branch_directory(field: dict[str, Any], branch: str) -> str:
    return f"{field['directory_prefix']}_{branch}"


def field_incar_changes(field: dict[str, Any], efield_value: float) -> dict[str, str]:
    """The *only* INCAR tags this stage touches. Everything else is inherited."""

    changes: dict[str, str] = {
        "LDIPOL": fortran_bool(bool(field["ldipol"])),
        "IDIPOL": str(int(field["idipol"])),
        "EFIELD": f"{efield_value:.6f}",
    }
    if field.get("dipol"):
        changes["DIPOL"] = " ".join(f"{value:.6f}" for value in field["dipol"])
    changes.update(field.get("incar_extra") or {})
    return changes


def _safe_write(stream: Any, text: str) -> str:
    """Write ``text``, degrading non-ASCII to ASCII on a legacy console."""

    try:
        stream.write(text)
        stream.flush()
        return text
    except UnicodeEncodeError:
        fallback = text.replace("Å", "A")
        try:
            stream.write(fallback)
            stream.flush()
            return fallback
        except UnicodeEncodeError:
            encoding = getattr(stream, "encoding", None) or "ascii"
            fallback = fallback.encode(encoding, "replace").decode(encoding, "replace")
            stream.write(fallback)
            stream.flush()
            return fallback


def field_config(campaign: Campaign) -> dict[str, Any]:
    """The validated ``external_field`` block, or refuse if none is configured."""

    field = dict(campaign.external_field)
    mode = str(field.get("mode", "none"))
    if mode == "none":
        raise SafetyError(
            "No external field is configured. Add an `external_field:` block with "
            "`mode: static_vasp` and an explicit `vacuum_axis` to the campaign "
            "(see docs/external_fields.md). Zero-field campaigns never need this stage."
        )
    if mode != "static_vasp":
        raise SafetyError(f"external_field.mode {mode!r} is not handled by the efield stage")
    return field


# --------------------------------------------------------------------------- #
# geometry inspection
# --------------------------------------------------------------------------- #
def _dot(left: list[float], right: list[float]) -> float:
    return sum(a * b for a, b in zip(left, right, strict=True))


def _norm(vector: list[float]) -> float:
    return _dot(vector, vector) ** 0.5


def inspect_geometry(poscar_path: Path, axis: str) -> dict[str, Any]:
    """Vacuum gap and cell-orientation diagnostics along ``axis``."""

    poscar = read_poscar(poscar_path)
    index = axis_index(axis)
    window = vacuum_window(poscar, index)

    # Does lattice vector `index` actually point along Cartesian `axis`? If not,
    # the x/y/z label -- and therefore the IDIPOL mapping -- means something
    # other than the user probably assumes.
    vector = poscar.lattice[index]
    length = _norm(vector)
    alignment = abs(vector[index]) / length if length else 0.0

    # Is it perpendicular to the other two? The sawtooth dipole correction and
    # the planar average both assume it is.
    orthogonality = []
    for other in (0, 1, 2):
        if other == index:
            continue
        other_length = _norm(poscar.lattice[other])
        cosine = abs(_dot(vector, poscar.lattice[other])) / (length * other_length) if length and other_length else 0.0
        orthogonality.append(cosine)
    max_cosine = max(orthogonality) if orthogonality else 0.0

    return {
        "poscar": str(poscar_path),
        "n_ions": poscar.n_ions,
        "axis": axis,
        "axis_length_angstrom": round(window["axis_length_angstrom"], 4),
        "vacuum_gap_angstrom": round(window["gap_angstrom"], 4),
        "vacuum_start_fraction": round(window["start_fraction"], 6),
        "axis_alignment": round(alignment, 6),
        "max_offdiagonal_cosine": round(max_cosine, 6),
        "cell_axis_aligned": alignment > 1.0 - 1e-3,
        "cell_orthogonal_to_axis": max_cosine < 1e-3,
    }


def _mean_band_gap(campaign: Campaign) -> float | None:
    """Mean band gap from ``inamd ksplot``, when it has been run."""

    stats = campaign.stage_dir("snapshots") / "bandgap_stats.json"
    if not stats.is_file():
        return None
    try:
        payload = json.loads(stats.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return None
    value = payload.get("mean_gap_ev")
    return float(value) if isinstance(value, (int, float)) else None


# --------------------------------------------------------------------------- #
# frame selection
# --------------------------------------------------------------------------- #
def _snapshot_folders(campaign: Campaign) -> list[str]:
    root = campaign.stage_dir("snapshots")
    manifest = root / "snapshots_manifest.json"
    if not manifest.is_file():
        raise SafetyError(
            "Run `inamd snapshots prepare` first: the static-field stage reuses the existing trajectory "
            "geometries and never generates its own."
        )
    try:
        folders = list(json.loads(manifest.read_text(encoding="utf-8")).get("folders", []))
    except json.JSONDecodeError:
        folders = []
    if not folders:
        digits = int(campaign.snapshots["digits"])
        folders = sorted(
            path.name for path in root.iterdir() if path.is_dir() and path.name.isdigit() and len(path.name) == digits
        )
    if not folders:
        raise SafetyError(f"No snapshot folders under {root}; run `inamd snapshots prepare` first.")
    return folders


def select_frames(campaign: Campaign, field: dict[str, Any], override: list[int] | None = None) -> dict[str, Any]:
    """Resolve the frame window -- all folders, or the small validation window."""

    folders = _snapshot_folders(campaign)
    window = override if override is not None else field.get("frames")
    if window is None:
        selected = folders
        first, last = int(folders[0]), int(folders[-1])
        is_window = False
    else:
        first, last = int(window[0]), int(window[1])
        if first > last:
            raise SafetyError(f"Frame window must satisfy first <= last (got {first} > {last})")
        selected = [name for name in folders if first <= int(name) <= last]
        if not selected:
            raise SafetyError(
                f"No snapshot folders in the requested frame window [{first}, {last}]; "
                f"prepared folders run {folders[0]}..{folders[-1]}."
            )
        is_window = True
    return {
        "first": int(selected[0]),
        "last": int(selected[-1]),
        "count": len(selected),
        "total_available": len(folders),
        "validation_window": is_window and len(selected) < len(folders),
        "folders": selected,
    }


# --------------------------------------------------------------------------- #
# validation
# --------------------------------------------------------------------------- #
def _validate(campaign: Campaign, field: dict[str, Any], frames: dict[str, Any]) -> tuple[list[str], dict[str, Any]]:
    """Refuse the unsafe, warn loudly about the questionable."""

    warnings: list[str] = []

    # --- geometry source: reused, never re-run ---------------------------- #
    if field.get("biased_aimd"):
        raise SafetyError(
            "external_field.biased_aimd is true, but generating biased AIMD is explicitly out of scope. "
            "This stage recomputes the electronic structure on the EXISTING nuclear trajectory only. "
            "Set biased_aimd: false."
        )
    if not field.get("reuse_geometry", True):
        raise SafetyError(
            "external_field.reuse_geometry is false, which would require biased AIMD -- explicitly out of "
            "scope. This stage reuses the existing trajectory geometries. Set reuse_geometry: true."
        )

    # --- field magnitude --------------------------------------------------- #
    magnitude = float(field["efield"])
    if magnitude > float(field["refuse_efield"]):
        raise SafetyError(
            f"external_field.efield = {magnitude} eV/Angstrom exceeds refuse_efield = "
            f"{field['refuse_efield']} eV/Angstrom ("
            f"{magnitude * VOLT_PER_METRE_PER_EV_PER_ANGSTROM:.3g} V/m). That is far beyond a physically "
            "meaningful interfacial field and will not describe a device bias. Lower it, or raise "
            "external_field.refuse_efield deliberately."
        )
    if magnitude > float(field["warn_efield"]):
        warnings.append(
            f"EFIELD magnitude {magnitude} eV/Angstrom is above warn_efield "
            f"{field['warn_efield']} eV/Angstrom ({magnitude * VOLT_PER_METRE_PER_EV_PER_ANGSTROM:.3g} V/m) "
            "-- unusually strong for a slab calculation; confirm it is what you intend."
        )

    # --- dipole correction -------------------------------------------------- #
    if not field["ldipol"]:
        if not field.get("allow_ldipol_false"):
            raise SafetyError(
                "external_field.ldipol is false. Without LDIPOL = .TRUE. the sawtooth dipole correction is "
                "not applied, so a slab in a periodic cell sees its own image field and the applied EFIELD "
                "is not what you asked for. Set ldipol: true, or set allow_ldipol_false: true to proceed "
                "deliberately."
            )
        warnings.append(
            "LDIPOL = .FALSE. (allowed via allow_ldipol_false): no sawtooth dipole correction is applied, so "
            "periodic images and the applied field are not separated. Results are not a clean slab bias."
        )
    if field["ldipol"] and not field.get("dipol"):
        warnings.append(
            "external_field.dipol is not set; VASP will pick the dipole centre itself, which can be unstable "
            "for a slab. Consider setting it to a point inside the vacuum or at the slab centre."
        )

    # --- slab / vacuum geometry --------------------------------------------- #
    snapshots_root = campaign.stage_dir("snapshots")
    poscar = snapshots_root / frames["folders"][0] / "POSCAR"
    if not poscar.is_file():
        raise SafetyError(f"Missing geometry {poscar}; run `inamd snapshots prepare` first.")
    geometry = inspect_geometry(poscar, str(field["vacuum_axis"]))

    minimum = float(field["min_vacuum_angstrom"])
    if geometry["vacuum_gap_angstrom"] < minimum:
        message = (
            f"No vacuum/slab geometry detected along {field['vacuum_axis']}: the largest ion-free gap is "
            f"{geometry['vacuum_gap_angstrom']} Angstrom, below min_vacuum_angstrom = {minimum}. A static "
            "slab bias with a sawtooth dipole correction is only meaningful for a slab separated by vacuum. "
            "Check that vacuum_axis names the right direction."
        )
        if not field.get("allow_no_vacuum"):
            raise SafetyError(message + " Set allow_no_vacuum: true to proceed deliberately.")
        warnings.append("(allowed via allow_no_vacuum) " + message)

    if not geometry["cell_axis_aligned"]:
        warnings.append(
            f"Lattice vector {axis_index(field['vacuum_axis']) + 1} is not aligned with the Cartesian "
            f"{field['vacuum_axis']} axis (alignment {geometry['axis_alignment']}). IDIPOL selects a LATTICE "
            "VECTOR, so the vacuum_axis label and IDIPOL may not mean what you expect."
        )
    if not geometry["cell_orthogonal_to_axis"]:
        warnings.append(
            f"The cell is not orthogonal along {field['vacuum_axis']} (max off-diagonal cosine "
            f"{geometry['max_offdiagonal_cosine']}). The dipole correction and the planar-averaged potential "
            "both assume the field axis is perpendicular to the slab."
        )

    # --- potential drop across the cell vs the band gap ---------------------- #
    drop = magnitude * geometry["axis_length_angstrom"]
    geometry["potential_drop_ev"] = round(drop, 4)
    gap = _mean_band_gap(campaign)
    geometry["mean_band_gap_ev"] = gap
    if gap:
        if drop > gap:
            warnings.append(
                f"The potential drop across the cell ({drop:.3f} eV = EFIELD x {geometry['axis_length_angstrom']} "
                f"Angstrom) EXCEEDS the mean band gap ({gap} eV). Expect field-induced charge leakage / "
                "Zener-type artefacts rather than a physical bias. Reduce the field."
            )
        elif drop > 0.5 * gap:
            warnings.append(
                f"The potential drop across the cell ({drop:.3f} eV) is more than half the mean band gap "
                f"({gap} eV). Check the state ordering and occupations carefully before trusting the result."
            )
    else:
        warnings.append(
            f"The potential drop across the cell is {drop:.3f} eV; the band gap is unknown here (run "
            "`inamd ksplot` to record it). Keep the drop well below the gap."
        )

    # --- the sign convention is never assumed -------------------------------- #
    if not field.get("sign_convention_verified"):
        warnings.append(
            "Field sign convention is UNVERIFIED. " + _SIGN_NOTE
        )
    return warnings, geometry


# --------------------------------------------------------------------------- #
# banner
# --------------------------------------------------------------------------- #
def render_banner(plan: dict[str, Any]) -> str:
    """The unambiguous dry-run summary. Expensive mistakes start here."""

    lines: list[str] = []
    for branch in plan["branches"]:
        lines.append(f"--- {branch['directory']} ---")
        lines.append(f"External-field mode: {plan['field_mode'].upper()}")
        lines.append(f"Vacuum axis: {plan['vacuum_axis']}")
        lines.append(f"IDIPOL: {plan['idipol']}")
        lines.append(f"EFIELD: {branch['efield_display']} eV/Å")
        lines.append(f"LDIPOL: {'TRUE' if plan['ldipol'] else 'FALSE'}")
        lines.append(f"Geometry source: {plan['geometry_source']}")
        lines.append(f"Biased AIMD: {'YES' if plan['biased_aimd'] else 'NO'}")
        lines.append(
            f"Electronic structure will be recomputed: {'YES' if plan['recompute_electronic_structure'] else 'NO'}"
        )
        lines.append("")

    frames = plan["frames"]
    scope = "validation window" if frames["validation_window"] else "all"
    lines.append(
        f"Frames: {frames['first']:0{plan['digits']}d}-{frames['last']:0{plan['digits']}d} "
        f"({frames['count']} of {frames['total_available']}, {scope})"
    )
    if plan["sign_convention"]["verified"]:
        lines.append("Field sign convention: user-verified (see docs/external_fields.md)")
    else:
        lines.append(
            "Field sign convention: UNVERIFIED - 'plus'/'minus' name the sign of the VASP EFIELD tag only."
        )
        lines.append(
            "Verify from the planar-averaged LOCPOT which sign drives electrons toward the acceptor "
            "(docs/external_fields.md)."
        )
    for warning in plan["warnings"]:
        lines.append(f"WARNING: {warning}")
    return "\n".join(lines)


def _emit_banner(plan: dict[str, Any]) -> None:
    """Banner to stderr so stdout stays exactly one JSON object."""

    _safe_write(sys.stderr, "\n" + plan["banner"] + "\n\n")


# --------------------------------------------------------------------------- #
# plan
# --------------------------------------------------------------------------- #
def plan_efield(
    campaign: Campaign,
    *,
    frames: list[int] | None = None,
    branches: list[str] | None = None,
) -> dict[str, Any]:
    """Validate everything and describe exactly what would be written."""

    field = field_config(campaign)
    if branches:
        requested = {str(name).strip().lower() for name in branches}
        unknown = sorted(requested - set(FIELD_BRANCHES))
        if unknown:
            raise SafetyError(f"Unknown field branch(es) {unknown}; expected a subset of {list(FIELD_BRANCHES)}")
        selected_branches = [name for name in FIELD_BRANCHES if name in requested and name in field["branches"]]
        if not selected_branches:
            raise SafetyError(
                f"None of the requested branches {sorted(requested)} are configured in "
                f"external_field.branches ({field['branches']})."
            )
    else:
        selected_branches = list(field["branches"])

    selection = select_frames(campaign, field, override=frames)
    warnings, geometry = _validate(campaign, field, selection)

    root = campaign.stage_dir(STAGE)
    magnitude = float(field["efield"])
    digits = int(campaign.snapshots["digits"])
    branch_rows = []
    for name in selected_branches:
        value = branch_efield(name, magnitude)
        directory = branch_directory(field, name)
        branch_rows.append(
            {
                "branch": name,
                "directory": directory,
                "path": str(root / directory),
                "efield": value,
                "efield_display": format_efield(value),
                "incar_changes": field_incar_changes(field, value),
            }
        )

    plan = {
        "stage": STAGE,
        # Named `field_mode`, not `mode`: every stage reserves `mode` for its run
        # mode (dry-run / prepared / submitted), and a collision here would have
        # silently reported a real run as a dry run.
        "field_mode": field["mode"],
        "campaign": str(campaign.path),
        "root": str(root),
        "snapshots_root": str(campaign.stage_dir("snapshots")),
        "parent_incar": str(campaign.stage_dir("snapshots") / "INCAR"),
        "digits": digits,
        "vacuum_axis": field["vacuum_axis"],
        "idipol": field["idipol"],
        "idipol_source": field.get("idipol_source", "derived from vacuum_axis"),
        "ldipol": bool(field["ldipol"]),
        "dipol": field.get("dipol"),
        "efield_magnitude_ev_per_angstrom": magnitude,
        "efield_magnitude_v_per_m": magnitude * VOLT_PER_METRE_PER_EV_PER_ANGSTROM,
        "geometry_source": "existing trajectory",
        "reuse_geometry": bool(field.get("reuse_geometry", True)),
        "biased_aimd": bool(field.get("biased_aimd", False)),
        "recompute_electronic_structure": True,
        "branches": branch_rows,
        "frames": {key: value for key, value in selection.items() if key != "folders"},
        "geometry": geometry,
        "sign_convention": {
            "verified": bool(field.get("sign_convention_verified", False)),
            "note": _SIGN_NOTE,
        },
        "warnings": warnings,
    }
    plan["banner"] = render_banner(plan)
    return plan


# --------------------------------------------------------------------------- #
# prepare
# --------------------------------------------------------------------------- #
def prepare_efield(
    campaign: Campaign,
    *,
    frames: list[int] | None = None,
    branches: list[str] | None = None,
    dry_run: bool = False,
    force: bool = False,
) -> dict[str, Any]:
    """Write the ``B_field_*`` trees, reusing the existing snapshot geometries."""

    from .snapshots import _link_or_copy

    field = field_config(campaign)
    plan = plan_efield(campaign, frames=frames, branches=branches)
    if dry_run:
        return {**plan, "mode": "dry-run"}

    folders: list[str] = select_frames(campaign, field, override=frames)["folders"]
    snapshots_root = campaign.stage_dir("snapshots")
    parent_incar = Path(plan["parent_incar"])
    if not parent_incar.is_file():
        raise SafetyError(
            f"No parent INCAR at {parent_incar}. `inamd snapshots prepare` stages it (with the campaign's "
            "NBANDS decision); the field branches inherit every setting from it."
        )
    root = campaign.stage_dir(STAGE)
    link_names = [str(name) for name in campaign.snapshots.get("link_inputs", ["INCAR", "KPOINTS", "POTCAR"])]

    for row in plan["branches"]:
        if Path(row["path"]).exists() and not force:
            raise SafetyError(f"{row['path']} already exists. Re-run with --force, or move it aside.")

    root.mkdir(parents=True, exist_ok=True)
    written: list[dict[str, Any]] = []
    link_modes: set[str] = set()
    for row in plan["branches"]:
        branch_root = Path(row["path"])
        branch_root.mkdir(parents=True, exist_ok=True)

        # Inherit the parent INCAR verbatim, then change only the field tags.
        branch_incar = branch_root / "INCAR"
        branch_incar.write_bytes(parent_incar.read_bytes())
        update_incar(branch_incar, row["incar_changes"])
        for name in ("KPOINTS", "POTCAR"):
            source = snapshots_root / name
            if source.is_file():
                (branch_root / name).write_bytes(source.read_bytes())

        for folder in folders:
            source_poscar = snapshots_root / folder / "POSCAR"
            if not source_poscar.is_file():
                raise SafetyError(f"Missing geometry {source_poscar}; re-run `inamd snapshots prepare`.")
            target = branch_root / folder
            target.mkdir(parents=True, exist_ok=True)
            (target / "POSCAR").write_bytes(source_poscar.read_bytes())
            for name in link_names:
                shared = branch_root / name
                if shared.is_file():
                    link_modes.add(_link_or_copy(shared, target / name))

        branch_manifest = {
            "format": "namdforge-efield-branch",
            "schema_version": 1,
            "branch": row["branch"],
            "efield_ev_per_angstrom": row["efield"],
            "efield_display": row["efield_display"],
            "vacuum_axis": plan["vacuum_axis"],
            "idipol": plan["idipol"],
            "ldipol": plan["ldipol"],
            "incar_changes": row["incar_changes"],
            "parent_incar": str(parent_incar),
            "geometry_source": "existing trajectory (snapshots/)",
            "biased_aimd": False,
            "folders": folders,
            "sign_convention": plan["sign_convention"],
        }
        (branch_root / "branch_manifest.json").write_text(
            json.dumps(branch_manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        written.append({"branch": row["branch"], "directory": row["directory"], "folders": len(folders)})

    manifest = write_manifest(
        root,
        STAGE,
        {**{key: value for key, value in plan.items() if key != "banner"}, "folders": folders, "written": written},
    )
    audit = audit_efield(campaign)
    state = StateStore(campaign.root)
    state.event(
        "efield.prepare",
        field_mode=plan["field_mode"],
        vacuum_axis=plan["vacuum_axis"],
        idipol=plan["idipol"],
        efield=plan["efield_magnitude_ev_per_angstrom"],
        branches=[row["branch"] for row in plan["branches"]],
        frames=plan["frames"]["count"],
        sign_convention_verified=plan["sign_convention"]["verified"],
    )
    state.artifact("efield_manifest", manifest)
    return {
        **plan,
        "mode": "prepared",
        "written": written,
        "link_mode": sorted(link_modes),
        "manifest": str(manifest),
        "audit_status": audit["status"],
    }


# --------------------------------------------------------------------------- #
# launch
# --------------------------------------------------------------------------- #
def launch_efield(
    campaign: Campaign,
    *,
    branches: list[str] | None = None,
    chunk: int | None = None,
    execute: bool = False,
) -> dict[str, Any]:
    """Render (and with ``--execute`` submit) the biased single-point SCFs.

    Geometries are fixed: this re-runs the electronic structure only, exactly
    like ``inamd waverun`` does for the zero-field trajectory.
    """

    from .waverun import _chunks, _loop_command

    field_config(campaign)  # refuse early if no external field is configured
    root = campaign.stage_dir(STAGE)
    manifest_path = root / f"{STAGE}_manifest.json"
    if not manifest_path.is_file():
        raise SafetyError("Run `inamd efield prepare` first.")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    folders: list[str] = list(manifest.get("folders", []))
    if not folders:
        raise SafetyError(f"{manifest_path} lists no folders; re-run `inamd efield prepare`.")

    profile = load_profile(campaign.profile_path)
    if "vasp_nac" not in profile["jobs"]:
        raise SafetyError("Scheduler profile has no 'vasp_nac' job")
    vasp_command = str(profile["jobs"]["vasp_nac"].get("command", "")).strip() or "vasp_gam"
    digits = int(campaign.snapshots["digits"])

    wanted = {str(name).strip().lower() for name in branches} if branches else None
    rows: list[dict[str, Any]] = []
    scripts: list[str] = []
    for row in manifest.get("branches", []):
        if wanted is not None and row["branch"] not in wanted:
            continue
        branch_root = Path(row["path"])
        if not branch_root.is_dir():
            raise SafetyError(f"{branch_root} is missing; re-run `inamd efield prepare`.")
        size = chunk or len(folders)
        for block in _chunks(folders, size):
            name = f"{campaign.name}_efield_{row['branch']}_{block[0]}-{block[-1]}"
            command = _loop_command(branch_root, block[0], block[-1], digits, vasp_command)
            script = render_job(
                profile, "vasp_nac", command=command, job_name=name, working_directory=branch_root.as_posix()
            )
            script_path = branch_root / f"{name}.sh"
            write_job(script_path, script, force=True)
            scripts.append(str(script_path))
            outcome = submit(profile, script_path, execute=execute)
            rows.append({"job": name, "branch": row["branch"], "range": f"{block[0]}-{block[-1]}", **outcome})

    if not rows:
        raise SafetyError("No prepared branches matched the request.")
    StateStore(campaign.root).event("efield.launch", execute=execute, jobs=len(rows))
    return {
        "mode": "submitted" if execute else "dry-run",
        "stage": STAGE,
        "root": str(root),
        "jobs": rows,
        "scripts": scripts,
        "sign_convention": manifest.get("sign_convention", {}),
        "hint": None if execute else "review the generated *.sh, then re-run with --execute",
    }


# --------------------------------------------------------------------------- #
# LOCPOT inspection
# --------------------------------------------------------------------------- #
def locpot_efield(
    campaign: Campaign,
    *,
    branches: list[str] | None = None,
    frame: int | None = None,
    execute: bool = False,
    force: bool = False,
) -> dict[str, Any]:
    """Prepare (and, where a LOCPOT already exists, evaluate) the planar average.

    This is the step that lets a user verify the field orientation and the
    potential discontinuity on ONE frame before committing thousands.
    """

    field = field_config(campaign)
    root = campaign.stage_dir(STAGE)
    manifest_path = root / f"{STAGE}_manifest.json"
    if not manifest_path.is_file():
        raise SafetyError("Run `inamd efield prepare` first.")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    folders: list[str] = list(manifest.get("folders", []))
    if not folders:
        raise SafetyError(f"{manifest_path} lists no folders; re-run `inamd efield prepare`.")

    digits = int(campaign.snapshots["digits"])
    if frame is None:
        folder = folders[0]
    else:
        folder = f"{int(frame):0{digits}d}"
        if folder not in folders:
            raise SafetyError(f"Frame {folder} is not prepared; available: {folders[0]}..{folders[-1]}.")

    profile = load_profile(campaign.profile_path)
    vasp_command = str(profile["jobs"].get("vasp_nac", {}).get("command", "")).strip() or "vasp_gam"
    axis = str(field["vacuum_axis"])
    wanted = {str(name).strip().lower() for name in branches} if branches else None

    results: list[dict[str, Any]] = []
    for row in manifest.get("branches", []):
        if wanted is not None and row["branch"] not in wanted:
            continue
        branch_root = Path(row["path"])
        check_dir = branch_root / "locpot_check" / folder
        if check_dir.exists() and not force:
            raise SafetyError(f"{check_dir} already exists; re-run with --force.")
        check_dir.mkdir(parents=True, exist_ok=True)

        source = branch_root / folder
        (check_dir / "POSCAR").write_bytes((source / "POSCAR").read_bytes())
        incar = check_dir / "INCAR"
        incar.write_bytes((branch_root / "INCAR").read_bytes())
        # LVHAR writes the electrostatic (ionic + Hartree) potential only -- the
        # right quantity for reading off an applied field. LCHARG is inherited.
        update_incar(incar, {"LVHAR": ".TRUE.", "LWAVE": ".FALSE.", "NSW": "0"})
        for name in ("KPOINTS", "POTCAR"):
            if (branch_root / name).is_file():
                (check_dir / name).write_bytes((branch_root / name).read_bytes())

        script_name = f"run_locpot_{row['branch']}_{folder}"
        script = render_job(
            profile,
            "vasp_nac",
            command=f"{vasp_command}\n",
            job_name=f"{campaign.name}_{script_name}",
            working_directory=check_dir.as_posix(),
        )
        script_path = check_dir / f"{script_name}.sh"
        write_job(script_path, script, force=True)
        outcome = submit(profile, script_path, execute=execute)

        entry: dict[str, Any] = {
            "branch": row["branch"],
            "efield_display": row["efield_display"],
            "directory": str(check_dir),
            "script": str(script_path),
            "job": outcome,
            "analysis": {"status": "pending", "reason": "no LOCPOT yet -- run the job above"},
        }
        locpot_path = check_dir / "LOCPOT"
        if locpot_path.is_file() and locpot_path.stat().st_size:
            entry["analysis"] = _analyse_locpot(locpot_path, axis, check_dir, row, requested=float(row["efield"]))
        results.append(entry)

    if not results:
        raise SafetyError("No prepared branches matched the request.")

    helper = _write_planar_average_helper(root, axis, force=True)
    StateStore(campaign.root).event("efield.locpot", frame=folder, branches=[r["branch"] for r in results])
    return {
        "mode": "submitted" if execute else "dry-run",
        "stage": STAGE,
        "frame": folder,
        "vacuum_axis": axis,
        "helper_script": str(helper),
        "branches": results,
        "sign_convention": manifest.get("sign_convention", {}),
        "next": (
            "Run the prepared job(s), then re-run `inamd efield locpot` to read the planar average. Compare "
            "the measured vacuum slope with the requested EFIELD, locate the acceptor along the vacuum axis, "
            "and only then set external_field.sign_convention_verified: true."
        ),
    }


def _analyse_locpot(
    locpot_path: Path, axis: str, out_dir: Path, row: dict[str, Any], *, requested: float
) -> dict[str, Any]:
    """Planar-average an existing LOCPOT and report -- never interpret -- the field."""

    locpot = read_locpot(locpot_path)
    positions, values = planar_average(locpot, axis)
    profile = potential_profile(locpot, axis)
    table = write_planar_average(
        out_dir / f"locpot_planar_average_{row['branch']}.dat",
        positions,
        values,
        comment=(
            f"branch {row['branch']}  EFIELD {row['efield_display']} eV/Angstrom  axis {axis}\n" + _SIGN_NOTE
        ),
    )
    plot = plot_planar_average(
        out_dir / f"locpot_planar_average_{row['branch']}.png",
        positions,
        values,
        title=f"{row['branch']}  EFIELD {row['efield_display']} eV/Angstrom",
        axis_label=axis,
    )
    measured = profile["vacuum_slope_ev_per_angstrom"]
    notes = []
    if abs(requested) > 1e-9 and abs(abs(measured) - abs(requested)) > 0.25 * abs(requested):
        notes.append(
            f"measured vacuum slope {measured} eV/Angstrom differs from the requested magnitude "
            f"{abs(requested)} by more than 25% -- check LDIPOL/IDIPOL and the vacuum region"
        )
    if profile["vacuum_fit_max_residual_ev"] > 0.05:
        notes.append(
            f"the vacuum potential is not linear (max fit residual {profile['vacuum_fit_max_residual_ev']} eV); "
            "the vacuum may be too thin or the slab not centred"
        )
    return {
        "status": "analysed",
        "table": str(table),
        "plot": plot,
        "requested_efield_ev_per_angstrom": requested,
        **profile,
        "checks": notes,
    }


_HELPER_SOURCE = '''#!/usr/bin/env python3
"""Planar-average a VASP LOCPOT along one axis (standalone; needs only numpy).

Written by `inamd efield locpot` so the profile can be inspected on a cluster
where namdforge is not installed.

    python planar_average.py LOCPOT --axis @AXIS@ --out profile.dat

The sign convention is yours to establish: LOCPOT holds the local potential
seen by an electron (eV), so electrons are driven toward LOWER values. Locate
the acceptor along this axis before reading any physical direction into the
"plus" / "minus" branch labels.
"""

import argparse

import numpy as np

AXES = {"x": 0, "y": 1, "z": 2}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("locpot", nargs="?", default="LOCPOT")
    parser.add_argument("--axis", default="@AXIS@", choices=sorted(AXES))
    parser.add_argument("--out", default="locpot_planar_average.dat")
    args = parser.parse_args()

    lines = open(args.locpot, encoding="utf-8", errors="ignore").read().splitlines()
    scale = float(lines[1].split()[0])
    lattice = np.array([[float(v) for v in lines[i].split()[:3]] for i in (2, 3, 4)]) * scale
    n_ions = sum(int(v) for v in lines[6].split())
    index = 7
    if lines[index].strip()[:1].lower() == "s":
        index += 1
    index += 1 + n_ions
    while not lines[index].strip():
        index += 1
    ngx, ngy, ngz = (int(v) for v in lines[index].split())

    wanted = ngx * ngy * ngz
    flat = []
    for line in lines[index + 1:]:
        for token in line.split():
            try:
                flat.append(float(token))
            except ValueError:
                break
            if len(flat) == wanted:
                break
        if len(flat) == wanted:
            break
    grid = np.asarray(flat).reshape((ngx, ngy, ngz), order="F")

    axis = AXES[args.axis]
    average = grid.mean(axis=tuple(i for i in (0, 1, 2) if i != axis))
    length = float(np.linalg.norm(lattice[axis]))
    positions = np.arange(average.size) * (length / average.size)
    np.savetxt(args.out, np.column_stack([positions, average]),
               header="position_angstrom\\tpotential_eV", delimiter="\\t")
    print(f"wrote {args.out}: {average.size} points over {length:.3f} Angstrom along {args.axis}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''


def _write_planar_average_helper(root: Path, axis: str, *, force: bool = False) -> Path:
    path = root / "planar_average.py"
    if path.exists() and not force:
        return path
    root.mkdir(parents=True, exist_ok=True)
    path.write_text(_HELPER_SOURCE.replace("@AXIS@", axis), encoding="utf-8")
    return path


# --------------------------------------------------------------------------- #
# audit
# --------------------------------------------------------------------------- #
def audit_efield(campaign: Campaign) -> dict[str, Any]:
    """Per-branch readiness. Never PASS while the sign convention is unverified."""

    root = campaign.stage_dir(STAGE)
    if campaign.field_mode == "none":
        audit = {"status": "PENDING", "summary": "no external field configured (zero-field campaign)", "runs": []}
        return audit

    manifest_path = root / f"{STAGE}_manifest.json"
    if not manifest_path.is_file():
        audit = {
            "status": "PENDING",
            "summary": "external field configured but not prepared (`inamd efield prepare`)",
            "root": str(root),
            "runs": [],
        }
        write_audit(root, STAGE, audit)
        return audit

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    folders: list[str] = list(manifest.get("folders", []))
    rows: list[dict[str, Any]] = []

    for row in manifest.get("branches", []):
        branch_root = Path(row["path"])
        expected = f"{float(row['efield']):.6f}"
        staged = parse_incar(branch_root / "INCAR")
        missing = [name for name in folders if not (branch_root / name / "POSCAR").is_file()]
        if not branch_root.is_dir():
            status, detail = "FAIL", "branch directory missing"
        elif missing:
            status, detail = "FAIL", f"{len(missing)} folder(s) missing a POSCAR (first: {missing[0]})"
        elif staged.get("EFIELD", "").strip() != expected:
            status, detail = "FAIL", f"INCAR EFIELD is {staged.get('EFIELD')!r}, expected {expected!r}"
        elif str(staged.get("IDIPOL", "")).strip() != str(manifest.get("idipol")):
            status, detail = "FAIL", f"INCAR IDIPOL is {staged.get('IDIPOL')!r}, expected {manifest.get('idipol')}"
        else:
            done = sum(1 for name in folders if (branch_root / name / "OUTCAR").is_file())
            status = "PASS"
            detail = f"{len(folders)} folders, EFIELD {row['efield_display']} eV/A, {done} with an OUTCAR"
        rows.append({"status": status, "item": row["directory"], "detail": detail})

    verified = bool(manifest.get("sign_convention", {}).get("verified"))
    rows.append(
        {
            "status": "PASS" if verified else "WARN",
            "item": "<sign-convention>",
            "detail": (
                "user-verified from the planar-averaged LOCPOT"
                if verified
                else "UNVERIFIED -- " + _SIGN_NOTE
            ),
        }
    )
    for warning in manifest.get("warnings", []):
        rows.append({"status": "WARN", "item": "<validation>", "detail": warning})

    status = rollup_status([row["status"] for row in rows]) if rows else "PENDING"
    branch_dirs = {row["directory"] for row in manifest.get("branches", [])}
    prepared = sum(1 for row in rows if row["item"] in branch_dirs and row["status"] == "PASS")
    audit = {
        "status": status,
        "root": str(root),
        "field_mode": manifest.get("field_mode"),
        "vacuum_axis": manifest.get("vacuum_axis"),
        "idipol": manifest.get("idipol"),
        "efield_magnitude_ev_per_angstrom": manifest.get("efield_magnitude_ev_per_angstrom"),
        "branches": [row["directory"] for row in manifest.get("branches", [])],
        "frames": manifest.get("frames"),
        "sign_convention_verified": verified,
        "runs": rows,
        "summary": (
            f"{prepared}/{len(manifest.get('branches', []))} field branches prepared over {len(folders)} frames; "
            f"sign convention {'verified' if verified else 'UNVERIFIED'}"
        ),
    }
    write_audit(root, STAGE, audit, rows=rows)
    return audit


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _frames_from_args(args: argparse.Namespace) -> list[int] | None:
    if getattr(args, "frame", None) is not None:
        return [int(args.frame), int(args.frame)]
    if getattr(args, "frames", None):
        return [int(args.frames[0]), int(args.frames[1])]
    return None


def _cmd(args: argparse.Namespace) -> int:
    campaign = load_campaign(args.campaign)
    command = args.efield_command

    if command == "audit":
        _json(audit_efield(campaign))
        return 0
    if command == "plan":
        plan = plan_efield(campaign, frames=_frames_from_args(args), branches=args.branch)
        _emit_banner(plan)
        _json(plan)
        return 0
    if command == "prepare":
        result = prepare_efield(
            campaign,
            frames=_frames_from_args(args),
            branches=args.branch,
            dry_run=args.dry_run,
            force=args.force,
        )
        _emit_banner(result)
        _json(result)
        return 0
    if command == "launch":
        _json(launch_efield(campaign, branches=args.branch, chunk=args.chunk, execute=args.execute))
        return 0
    _json(
        locpot_efield(
            campaign,
            branches=args.branch,
            frame=args.frame,
            execute=args.execute,
            force=args.force,
        )
    )
    return 0


@register
def _register(commands: Any, add_campaign_option: Any) -> None:
    parser = commands.add_parser(
        STAGE,
        help="optional: static VASP slab bias on the existing trajectory (opt-in; see docs/external_fields.md)",
    )
    sub = parser.add_subparsers(dest="efield_command", required=True)

    def _branch_option(target: Any) -> None:
        target.add_argument(
            "--branch",
            action="append",
            choices=list(FIELD_BRANCHES),
            help="restrict to this branch (repeatable; default: every configured branch)",
        )

    plan = sub.add_parser("plan", help="Validate the field setup and print the dry-run banner")
    add_campaign_option(plan)
    _branch_option(plan)
    plan.add_argument("--frames", nargs=2, type=int, metavar=("FIRST", "LAST"), help="restrict to a frame window")
    plan.add_argument("--frame", type=int, help="restrict to a single frame (field-validation mode)")
    plan.set_defaults(func=_cmd)

    prepare = sub.add_parser("prepare", help="Write the B_field_* trees from the existing snapshot geometries")
    add_campaign_option(prepare)
    _branch_option(prepare)
    prepare.add_argument("--frames", nargs=2, type=int, metavar=("FIRST", "LAST"), help="restrict to a frame window")
    prepare.add_argument("--frame", type=int, help="restrict to a single frame (field-validation mode)")
    prepare.add_argument("--dry-run", action="store_true")
    prepare.add_argument("--force", action="store_true")
    prepare.set_defaults(func=_cmd)

    launch = sub.add_parser("launch", help="Render the biased single-point SCF jobs; submit only with --execute")
    add_campaign_option(launch)
    _branch_option(launch)
    launch.add_argument("--chunk", type=int, help="Folders per chunk job (default: one job per branch)")
    launch.add_argument("--execute", action="store_true")
    launch.set_defaults(func=_cmd)

    locpot = sub.add_parser("locpot", help="Prepare/read the planar-averaged LOCPOT to verify field orientation")
    add_campaign_option(locpot)
    _branch_option(locpot)
    locpot.add_argument("--frame", type=int, help="frame to inspect (default: the first prepared one)")
    locpot.add_argument("--execute", action="store_true")
    locpot.add_argument("--force", action="store_true")
    locpot.set_defaults(func=_cmd)

    audit = sub.add_parser("audit", help="Re-check the prepared field branches")
    add_campaign_option(audit)
    audit.set_defaults(func=_cmd)
