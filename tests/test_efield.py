"""Pathway B -- static VASP slab bias on an existing nuclear trajectory.

Covers configuration parsing, all three vacuum axes, the IDIPOL mapping, field
sign propagation, directory creation, parent-INCAR inheritance, the dry-run
banner, every refusal and escape hatch, the frame-validation window, and the
LOCPOT planar average.
"""

from __future__ import annotations

import textwrap
from pathlib import Path

import pytest

from namd_launcher._compat import parse_incar
from namd_launcher._locpot import planar_average, potential_profile, read_locpot
from namd_launcher.config import AXIS_TO_IDIPOL, IDIPOL_TO_AXIS, load_campaign
from namd_launcher.efield import (
    audit_efield,
    branch_efield,
    format_efield,
    launch_efield,
    locpot_efield,
    plan_efield,
    prepare_efield,
)
from namd_launcher.errors import ConfigurationError, SafetyError
from namd_launcher.snapshots import prepare_snapshots

from ._helpers import make_locpot, make_slab_xdatcar, run_cli

PARENT_INCAR = textwrap.dedent(
    """\
    SYSTEM = parent
    ENCUT  = 400
    ISMEAR = 0
    SIGMA  = 0.05
    PREC   = Normal
    LREAL  = AUTO
    NELM   = 120
    LWAVE  = .TRUE.          # CA-NAC needs the WAVECAR
    LORBIT = 11
    NSW    = 0
    NPAR   = 8
    """
)

AXES = ("x", "y", "z")


def build_campaign(root: Path, axis: str = "z", *, field_yaml: str | None = None, frames: int = 5):
    """A prepared slab campaign whose only vacuum direction is ``axis``."""

    make_slab_xdatcar(root / "traj" / "XDATCAR_FINAL", frames=frames, axis=axis)
    (root / "KPOINTS").write_text("k\n", encoding="utf-8")
    (root / "POTCAR").write_text("p\n", encoding="utf-8")
    (root / "INCAR").write_text(PARENT_INCAR, encoding="utf-8")

    path = root / "namd_campaign.yaml"
    base = path.read_text(encoding="utf-8")
    if field_yaml is None:
        field_yaml = f"  mode: static_vasp\n  vacuum_axis: {axis}\n  efield: 0.010\n"
    path.write_text(base + "external_field:\n" + field_yaml, encoding="utf-8")

    campaign = load_campaign(path)
    prepare_snapshots(campaign)
    return load_campaign(path)


def set_field(root: Path, field_yaml: str):
    """Rewrite only the ``external_field:`` block and reload."""

    path = root / "namd_campaign.yaml"
    head = path.read_text(encoding="utf-8").split("external_field:")[0]
    path.write_text(head + "external_field:\n" + field_yaml, encoding="utf-8")
    return load_campaign(path)


# --------------------------------------------------------------------------- #
# configuration parsing + IDIPOL mapping
# --------------------------------------------------------------------------- #
def test_axis_to_idipol_mapping_is_bijective() -> None:
    assert AXIS_TO_IDIPOL == {"x": 1, "y": 2, "z": 3}
    assert IDIPOL_TO_AXIS == {1: "x", 2: "y", 3: "z"}
    for axis, idipol in AXIS_TO_IDIPOL.items():
        assert IDIPOL_TO_AXIS[idipol] == axis


@pytest.mark.parametrize("axis", AXES)
def test_idipol_is_derived_from_the_configured_axis(campaign_dir: Path, axis: str) -> None:
    campaign = build_campaign(campaign_dir, axis)
    assert campaign.external_field["vacuum_axis"] == axis
    assert campaign.external_field["idipol"] == AXIS_TO_IDIPOL[axis]
    assert plan_efield(campaign)["idipol"] == AXIS_TO_IDIPOL[axis]


def test_vacuum_axis_is_required_and_never_defaults_to_z(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    with pytest.raises(ConfigurationError, match="vacuum_axis is required"):
        set_field(campaign_dir, "  mode: static_vasp\n  efield: 0.010\n")


def test_rejects_an_unknown_axis(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    with pytest.raises(ConfigurationError, match="must be one of"):
        set_field(campaign_dir, "  mode: static_vasp\n  vacuum_axis: w\n  efield: 0.010\n")


@pytest.mark.parametrize("axis", AXES)
def test_idipol_disagreeing_with_the_axis_is_refused(campaign_dir: Path, axis: str) -> None:
    build_campaign(campaign_dir, axis)
    wrong = {1: 2, 2: 3, 3: 1}[AXIS_TO_IDIPOL[axis]]
    with pytest.raises(ConfigurationError, match="disagrees with"):
        set_field(
            campaign_dir,
            f"  mode: static_vasp\n  vacuum_axis: {axis}\n  idipol: {wrong}\n  efield: 0.010\n",
        )


def test_explicit_agreeing_idipol_is_accepted(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "y")
    campaign = set_field(campaign_dir, "  mode: static_vasp\n  vacuum_axis: y\n  idipol: 2\n  efield: 0.010\n")
    assert campaign.external_field["idipol"] == 2
    assert "explicit" in campaign.external_field["idipol_source"]


def test_negative_magnitude_is_refused(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    with pytest.raises(ConfigurationError, match="must not be negative"):
        set_field(campaign_dir, "  mode: static_vasp\n  vacuum_axis: z\n  efield: -0.010\n")


def test_zero_magnitude_with_a_biased_branch_is_refused(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    with pytest.raises(ConfigurationError, match="would be biased"):
        set_field(campaign_dir, "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.0\n")


# --------------------------------------------------------------------------- #
# sign propagation + directory creation
# --------------------------------------------------------------------------- #
def test_branch_signs() -> None:
    assert branch_efield("minus", 0.01) == pytest.approx(-0.01)
    assert branch_efield("zero", 0.01) == 0.0
    assert branch_efield("plus", 0.01) == pytest.approx(+0.01)
    with pytest.raises(SafetyError):
        branch_efield("sideways", 0.01)


def test_format_efield_never_shows_a_biased_branch_as_zero() -> None:
    assert format_efield(0.0) == "0.000"
    assert format_efield(0.01) == "+0.010"
    assert format_efield(-0.01) == "-0.010"
    # too small for three decimals -- must not read as the zero-field control
    assert format_efield(1e-5) not in {"0.000", "+0.000"}


@pytest.mark.parametrize("axis", AXES)
def test_prepare_creates_branches_for_every_axis(campaign_dir: Path, axis: str) -> None:
    campaign = build_campaign(campaign_dir, axis)
    result = prepare_efield(campaign)
    root = campaign_dir / "efield"
    assert sorted(p.name for p in root.iterdir() if p.is_dir()) == [
        "B_field_minus",
        "B_field_plus",
        "B_field_zero",
    ]
    assert result["vacuum_axis"] == axis
    assert result["idipol"] == AXIS_TO_IDIPOL[axis]

    expected = {"minus": "-0.010000", "zero": "0.000000", "plus": "0.010000"}
    for branch, value in expected.items():
        tags = parse_incar(root / f"B_field_{branch}" / "INCAR")
        assert tags["EFIELD"] == value
        assert tags["IDIPOL"] == str(AXIS_TO_IDIPOL[axis])
        assert tags["LDIPOL"] == ".TRUE."


def test_folders_and_poscars_match_the_snapshots(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    prepare_efield(campaign)
    for branch in ("minus", "zero", "plus"):
        branch_root = campaign_dir / "efield" / f"B_field_{branch}"
        folders = sorted(p.name for p in branch_root.iterdir() if p.is_dir())
        assert folders == ["001", "002", "003"]
        for folder in folders:
            assert (branch_root / folder / "POSCAR").read_bytes() == (
                campaign_dir / "snapshots" / folder / "POSCAR"
            ).read_bytes()


def test_custom_directory_prefix(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    campaign = set_field(
        campaign_dir,
        "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.01\n  directory_prefix: BIAS\n  branches: [plus]\n",
    )
    prepare_efield(campaign)
    assert (campaign_dir / "efield" / "BIAS_plus").is_dir()


def test_only_configured_branches_are_created(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    campaign = set_field(
        campaign_dir, "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.01\n  branches: [zero, plus]\n"
    )
    prepare_efield(campaign)
    names = sorted(p.name for p in (campaign_dir / "efield").iterdir() if p.is_dir())
    assert names == ["B_field_plus", "B_field_zero"]


def test_zero_branch_only_campaign_is_valid(campaign_dir: Path) -> None:
    """The zero-field control alone must remain expressible and buildable."""

    build_campaign(campaign_dir, "z")
    campaign = set_field(
        campaign_dir, "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.0\n  branches: [zero]\n"
    )
    plan = plan_efield(campaign)
    assert [row["branch"] for row in plan["branches"]] == ["zero"]
    assert plan["branches"][0]["efield_display"] == "0.000"
    prepare_efield(campaign)
    assert parse_incar(campaign_dir / "efield" / "B_field_zero" / "INCAR")["EFIELD"] == "0.000000"


# --------------------------------------------------------------------------- #
# INCAR inheritance
# --------------------------------------------------------------------------- #
def test_parent_incar_is_inherited_and_only_field_tags_change(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    prepare_efield(campaign)
    parent = parse_incar(campaign_dir / "snapshots" / "INCAR")
    assert parent["ENCUT"] == "400" and parent["NBANDS"] == "8"

    for branch in ("minus", "zero", "plus"):
        path = campaign_dir / "efield" / f"B_field_{branch}" / "INCAR"
        child = parse_incar(path)
        changed = {key for key in set(parent) | set(child) if parent.get(key) != child.get(key)}
        assert changed == {"EFIELD", "LDIPOL", "IDIPOL"}, changed
        # every inherited electronic-structure setting survives untouched
        for key in ("ENCUT", "ISMEAR", "SIGMA", "PREC", "LREAL", "NELM", "LWAVE", "LORBIT", "NPAR", "NBANDS"):
            assert child[key] == parent[key]
        # ... including unrelated comments
        assert "# CA-NAC needs the WAVECAR" in path.read_text(encoding="utf-8")


def test_dipol_and_incar_extra_are_applied(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    campaign = set_field(
        campaign_dir,
        "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.01\n  branches: [plus]\n"
        "  dipol: [0.5, 0.5, 0.75]\n  incar_extra: {ALGO: Fast}\n",
    )
    prepare_efield(campaign)
    tags = parse_incar(campaign_dir / "efield" / "B_field_plus" / "INCAR")
    assert tags["DIPOL"] == "0.500000 0.500000 0.750000"
    assert tags["ALGO"] == "Fast"


# --------------------------------------------------------------------------- #
# the dry-run banner
# --------------------------------------------------------------------------- #
def test_banner_contains_every_required_field(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "x")
    banner = plan_efield(campaign)["banner"]
    for required in (
        "External-field mode: STATIC_VASP",
        "Vacuum axis: x",
        "IDIPOL: 1",
        "LDIPOL: TRUE",
        "Geometry source: existing trajectory",
        "Biased AIMD: NO",
        "Electronic structure will be recomputed: YES",
    ):
        assert required in banner, f"missing banner line: {required!r}"
    assert "EFIELD: +0.010 eV/" in banner
    assert "EFIELD: -0.010 eV/" in banner
    assert "EFIELD: 0.000 eV/" in banner
    assert "--- B_field_minus ---" in banner
    assert "--- B_field_zero ---" in banner
    assert "--- B_field_plus ---" in banner


def test_banner_warns_loudly_while_the_sign_convention_is_unverified(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    banner = plan_efield(campaign)["banner"]
    assert "Field sign convention: UNVERIFIED" in banner
    assert "sign of the VASP EFIELD tag only" in banner
    assert "LOCPOT" in banner


def test_banner_records_a_verified_sign_convention(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    campaign = set_field(
        campaign_dir,
        "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.01\n  sign_convention_verified: true\n",
    )
    banner = plan_efield(campaign)["banner"]
    assert "Field sign convention: user-verified" in banner
    assert "UNVERIFIED" not in banner


def test_cli_prints_the_banner_on_stderr_and_json_on_stdout(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "x")
    code, payload, stderr = run_cli(["efield", "plan"], cwd=campaign_dir)
    assert code == 0, stderr
    assert "_raw" not in payload, "stdout must remain exactly one JSON object"
    assert payload["vacuum_axis"] == "x" and payload["idipol"] == 1
    assert "External-field mode: STATIC_VASP" in stderr
    assert "Biased AIMD: NO" in stderr


def test_dry_run_prepare_writes_nothing(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    result = prepare_efield(campaign, dry_run=True)
    assert result["mode"] == "dry-run"
    assert "External-field mode: STATIC_VASP" in result["banner"]
    assert not (campaign_dir / "efield").exists()


# --------------------------------------------------------------------------- #
# frame-validation window
# --------------------------------------------------------------------------- #
def test_frame_window_prepares_only_the_selected_frames(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    result = prepare_efield(campaign, frames=[2, 3])
    assert result["frames"] == {
        "first": 2,
        "last": 3,
        "count": 2,
        "total_available": 3,
        "validation_window": True,
    }
    folders = sorted(p.name for p in (campaign_dir / "efield" / "B_field_plus").iterdir() if p.is_dir())
    assert folders == ["002", "003"]
    assert "validation window" in result["banner"]


def test_single_frame_window(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    campaign = set_field(campaign_dir, "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.01\n  frames: 2\n")
    result = prepare_efield(campaign)
    folders = sorted(p.name for p in (campaign_dir / "efield" / "B_field_zero").iterdir() if p.is_dir())
    assert folders == ["002"]
    assert result["frames"]["count"] == 1


def test_full_trajectory_is_not_flagged_as_a_validation_window(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    plan = plan_efield(campaign)
    assert plan["frames"]["validation_window"] is False
    assert ", all)" in plan["banner"]


def test_frame_window_outside_the_prepared_range_is_refused(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    with pytest.raises(SafetyError, match="No snapshot folders in the requested frame window"):
        plan_efield(campaign, frames=[90, 99])


# --------------------------------------------------------------------------- #
# refusals and escape hatches
# --------------------------------------------------------------------------- #
def test_refuses_an_absurd_field(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    campaign = set_field(campaign_dir, "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.9\n")
    with pytest.raises(SafetyError, match="exceeds refuse_efield"):
        plan_efield(campaign)


def test_warns_about_a_large_field(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    campaign = set_field(campaign_dir, "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.2\n")
    plan = plan_efield(campaign)
    assert any("above warn_efield" in warning for warning in plan["warnings"])
    assert any("WARNING:" in line for line in plan["banner"].splitlines())


def test_refuses_ldipol_false_unless_allowed(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    campaign = set_field(campaign_dir, "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.01\n  ldipol: false\n")
    with pytest.raises(SafetyError, match="sawtooth dipole correction"):
        plan_efield(campaign)

    campaign = set_field(
        campaign_dir,
        "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.01\n  ldipol: false\n  allow_ldipol_false: true\n",
    )
    plan = plan_efield(campaign)
    assert any("LDIPOL = .FALSE." in warning for warning in plan["warnings"])
    assert "LDIPOL: FALSE" in plan["banner"]


@pytest.mark.parametrize("vacuum_axis,dense_axis", [("z", "x"), ("x", "y"), ("y", "z")])
def test_refuses_when_no_vacuum_exists_along_the_chosen_axis(
    campaign_dir: Path, vacuum_axis: str, dense_axis: str
) -> None:
    """The slab has vacuum along one axis only; any other axis must be refused."""

    build_campaign(campaign_dir, vacuum_axis)
    campaign = set_field(campaign_dir, f"  mode: static_vasp\n  vacuum_axis: {dense_axis}\n  efield: 0.01\n")
    with pytest.raises(SafetyError, match="No vacuum/slab geometry detected"):
        plan_efield(campaign)

    campaign = set_field(
        campaign_dir,
        f"  mode: static_vasp\n  vacuum_axis: {dense_axis}\n  efield: 0.01\n  allow_no_vacuum: true\n",
    )
    plan = plan_efield(campaign)
    assert any("allow_no_vacuum" in warning for warning in plan["warnings"])


def test_refuses_biased_aimd(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    campaign = set_field(
        campaign_dir, "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.01\n  biased_aimd: true\n"
    )
    with pytest.raises(SafetyError, match="out of scope"):
        plan_efield(campaign)


def test_refuses_to_abandon_the_existing_geometries(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    campaign = set_field(
        campaign_dir, "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.01\n  reuse_geometry: false\n"
    )
    with pytest.raises(SafetyError, match="out of scope"):
        plan_efield(campaign)


def test_refuses_before_snapshots_are_prepared(campaign_dir: Path) -> None:
    make_slab_xdatcar(campaign_dir / "traj" / "XDATCAR_FINAL", frames=5, axis="z")
    path = campaign_dir / "namd_campaign.yaml"
    path.write_text(
        path.read_text(encoding="utf-8")
        + "external_field:\n  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.01\n",
        encoding="utf-8",
    )
    with pytest.raises(SafetyError, match="snapshots prepare"):
        plan_efield(load_campaign(path))


def test_refuses_to_overwrite_without_force(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    prepare_efield(campaign)
    with pytest.raises(SafetyError, match="already exists"):
        prepare_efield(campaign)
    prepare_efield(campaign, force=True)  # explicit override works


def test_warns_when_the_potential_drop_approaches_the_band_gap(campaign_dir: Path) -> None:
    build_campaign(campaign_dir, "z")
    (campaign_dir / "snapshots" / "bandgap_stats.json").write_text('{"mean_gap_ev": 0.4}\n', encoding="utf-8")
    campaign = set_field(campaign_dir, "  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.03\n")
    plan = plan_efield(campaign)
    # 0.03 eV/A x 30 A = 0.9 eV > 0.4 eV gap
    assert any("EXCEEDS the mean band gap" in warning for warning in plan["warnings"])


# --------------------------------------------------------------------------- #
# audit
# --------------------------------------------------------------------------- #
def test_audit_never_passes_while_the_sign_convention_is_unverified(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    prepare_efield(campaign)
    audit = audit_efield(campaign)
    assert audit["status"] == "WARN"
    assert audit["sign_convention_verified"] is False
    row = next(r for r in audit["runs"] if r["item"] == "<sign-convention>")
    assert row["status"] == "WARN"
    assert "UNVERIFIED" in row["detail"]


def test_audit_reports_the_configured_branches(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "y")
    prepare_efield(campaign)
    audit = audit_efield(campaign)
    assert audit["vacuum_axis"] == "y"
    assert audit["idipol"] == 2
    assert sorted(audit["branches"]) == ["B_field_minus", "B_field_plus", "B_field_zero"]
    assert "3/3 field branches prepared" in audit["summary"]


def test_audit_detects_a_tampered_incar(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    prepare_efield(campaign)
    from namd_launcher._compat import update_incar

    update_incar(campaign_dir / "efield" / "B_field_plus" / "INCAR", {"EFIELD": "0.5"})
    audit = audit_efield(campaign)
    assert audit["status"] == "FAIL"
    row = next(r for r in audit["runs"] if r["item"] == "B_field_plus")
    assert "expected" in row["detail"]


def test_campaign_audit_includes_efield_only_when_configured(campaign_dir: Path) -> None:
    from namd_launcher.audit import campaign_audit

    campaign = build_campaign(campaign_dir, "z")
    stages = {stage["stage"] for stage in campaign_audit(campaign)["stages"]}
    assert "efield" in stages


def test_build_plan_reports_the_field_only_when_configured(campaign_dir: Path) -> None:
    from namd_launcher.pipeline import build_plan

    campaign = build_campaign(campaign_dir, "x")
    plan = build_plan(campaign)
    assert plan["external_field"]["vacuum_axis"] == "x"
    assert plan["external_field"]["idipol"] == 1
    assert plan["external_field"]["sign_convention_verified"] is False


# --------------------------------------------------------------------------- #
# launch + LOCPOT
# --------------------------------------------------------------------------- #
def test_launch_is_a_dry_run_by_default(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    prepare_efield(campaign)
    result = launch_efield(campaign)
    assert result["mode"] == "dry-run"
    assert all(job["status"] == "planned" for job in result["jobs"])
    for script in result["scripts"]:
        assert Path(script).is_file()


def test_locpot_prepares_an_lvhar_single_point(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    prepare_efield(campaign)
    result = locpot_efield(campaign, frame=1)
    assert result["frame"] == "001"
    assert Path(result["helper_script"]).is_file()
    for entry in result["branches"]:
        tags = parse_incar(Path(entry["directory"]) / "INCAR")
        assert tags["LVHAR"] == ".TRUE."
        assert tags["LWAVE"] == ".FALSE."
        assert tags["NSW"] == "0"
        assert tags["ENCUT"] == "400"  # still inherited
        assert entry["analysis"]["status"] == "pending"
        assert Path(entry["script"]).is_file()


def test_locpot_reads_back_the_applied_field(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    prepare_efield(campaign)
    result = locpot_efield(campaign, frame=1)
    plus = next(Path(e["directory"]) for e in result["branches"] if e["branch"] == "plus")
    make_locpot(plus / "LOCPOT", (plus / "POSCAR").read_text(encoding="utf-8"), axis="z", slope=0.010)

    analysed = locpot_efield(campaign, frame=1, force=True)
    entry = next(e["analysis"] for e in analysed["branches"] if e["branch"] == "plus")
    assert entry["status"] == "analysed"
    assert entry["vacuum_slope_ev_per_angstrom"] == pytest.approx(0.010, abs=1e-3)
    assert entry["checks"] == []
    assert Path(entry["table"]).is_file()
    assert "electrons are driven toward LOWER values" in entry["interpretation"]


def test_locpot_flags_a_field_that_does_not_match_the_request(campaign_dir: Path) -> None:
    campaign = build_campaign(campaign_dir, "z")
    prepare_efield(campaign)
    result = locpot_efield(campaign, frame=1)
    plus = next(Path(e["directory"]) for e in result["branches"] if e["branch"] == "plus")
    make_locpot(plus / "LOCPOT", (plus / "POSCAR").read_text(encoding="utf-8"), axis="z", slope=0.10)

    analysed = locpot_efield(campaign, frame=1, force=True)
    entry = next(e["analysis"] for e in analysed["branches"] if e["branch"] == "plus")
    assert any("differs from the requested magnitude" in check for check in entry["checks"])


@pytest.mark.parametrize("axis", AXES)
def test_planar_average_is_correct_for_every_axis(campaign_dir: Path, tmp_path: Path, axis: str) -> None:
    """Exercises the Fortran (x-fastest) grid ordering on all three axes."""

    campaign = build_campaign(campaign_dir, axis)
    poscar = (campaign_dir / "snapshots" / "001" / "POSCAR").read_text(encoding="utf-8")
    shape = {"x": (40, 10, 12), "y": (10, 40, 12), "z": (10, 12, 40)}[axis]
    path = make_locpot(tmp_path / "LOCPOT", poscar, axis=axis, slope=0.02, shape=shape, trailer=True)

    locpot = read_locpot(path)
    assert locpot.shape == shape
    positions, values = planar_average(locpot, axis)
    assert len(values) == shape[{"x": 0, "y": 1, "z": 2}[axis]]
    # a pure ramp: the recovered gradient is the slope we wrote
    gradient = (values[-1] - values[0]) / (positions[-1] - positions[0])
    assert gradient == pytest.approx(0.02, rel=1e-6)
    assert potential_profile(locpot, axis)["vacuum_slope_ev_per_angstrom"] == pytest.approx(0.02, abs=1e-3)
    del campaign
