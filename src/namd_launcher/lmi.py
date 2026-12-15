"""Research preview -- NAMD-LMI: a time-dependent external-field pathway.

Pathway C of ``docs/external_fields.md``. Where the ``efield`` stage recomputes
every Kohn-Sham state under a *static* slab potential (pathway B), this one
leaves the KS states as the zero-field workflow produced them and adds a
**time-dependent light-matter coupling to the NAMD Hamiltonian**::

    H(t) = H_0(t) + H_field(t)

The two are not interchangeable: they make different physical approximations
and answer different questions. They therefore share no code path, no config
key and no CLI surface -- this module reads its own file
(``lmi/lmi_field.yaml``), never the campaign's ``external_field:`` block.

Nothing here computes or submits anything. ``status`` probes dependencies,
``plan`` prints what is reusable and what is missing, ``validate`` checks an
LMI field configuration, and ``export`` writes the stub config plus a design
note. Integrating a light-matter engine is deliberately left as a separate
piece of work rather than half-built here. See ``docs/namd-lmi.md``.
"""

from __future__ import annotations

import argparse
import json
import math
from collections.abc import Mapping
from importlib import resources
from importlib.util import find_spec
from pathlib import Path
from typing import Any

import yaml

from .cli import _json, register
from .config import Campaign, load_campaign
from .errors import ConfigurationError, SafetyError
from .state import StateStore

STAGE = "lmi"

LMI_SCHEMA_VERSION = 1
LMI_GAUGES = ("length", "velocity")
FIELD_KINDS = ("zero", "cw", "gaussian_pulse")
MATRIX_ELEMENT_SOURCES = ("waveder", "vaspwfc", "none")

#: reduced Planck constant in eV*fs -- converts a photon energy to rad/fs.
HBAR_EV_FS = 0.6582119569

DEFAULT_CONFIG_NAME = "lmi_field.yaml"


# --------------------------------------------------------------------------- #
# local coercers -- deliberately NOT shared with the campaign validator, so the
# boundary between pathway B and pathway C stays visible in the code as well.
# --------------------------------------------------------------------------- #
def _mapping(value: Any, where: str) -> dict[str, Any]:
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        raise ConfigurationError(f"{where} must be a mapping")
    return dict(value)


def _number(value: Any, where: str) -> float:
    if isinstance(value, bool) or value is None:
        raise ConfigurationError(f"{where} must be a number")
    try:
        return float(value)
    except (TypeError, ValueError) as exc:
        raise ConfigurationError(f"{where} must be a number") from exc


def _flag(value: Any, where: str) -> bool:
    if isinstance(value, bool):
        return value
    raise ConfigurationError(f"{where} must be a boolean (true/false)")


# --------------------------------------------------------------------------- #
# configuration schema
# --------------------------------------------------------------------------- #
def validate_lmi_config(data: Any, *, where: str = "lmi config") -> dict[str, Any]:
    """Validate one LMI field configuration document.

    Returns a normalised copy. Raises :class:`ConfigurationError` with a
    specific message for every rejection.
    """

    document = _mapping(data, where)
    version = document.get("schema_version")
    if version is None:
        raise ConfigurationError(f"{where}: schema_version is required")
    if isinstance(version, bool) or not isinstance(version, int) or version != LMI_SCHEMA_VERSION:
        raise ConfigurationError(f"{where}: only schema_version: {LMI_SCHEMA_VERSION} is supported (got {version!r})")

    block = _mapping(document.get("lmi"), f"{where}.lmi")
    if not block:
        raise ConfigurationError(f"{where}: an `lmi:` block is required")

    out: dict[str, Any] = {"schema_version": LMI_SCHEMA_VERSION}
    out["name"] = str(block.get("name", "")).strip() or "unnamed"
    out["enabled"] = _flag(block.get("enabled", False), f"{where}.lmi.enabled")

    gauge = str(block.get("gauge", "length")).strip().lower()
    if gauge not in LMI_GAUGES:
        raise ConfigurationError(f"{where}.lmi.gauge must be one of {LMI_GAUGES} (got {gauge!r})")
    out["gauge"] = gauge

    polarization = block.get("polarization", [0.0, 0.0, 1.0])
    if not isinstance(polarization, list) or len(polarization) != 3:
        raise ConfigurationError(f"{where}.lmi.polarization must be a list of three numbers")
    vector = [_number(item, f"{where}.lmi.polarization[{i}]") for i, item in enumerate(polarization)]
    norm = math.sqrt(sum(component * component for component in vector))
    if norm <= 0:
        raise ConfigurationError(f"{where}.lmi.polarization must be a non-zero vector")
    out["polarization"] = vector
    out["polarization_unit"] = [component / norm for component in vector]

    # ---- E(t) ------------------------------------------------------------- #
    field = _mapping(block.get("field"), f"{where}.lmi.field")
    if not field:
        raise ConfigurationError(f"{where}.lmi.field is required")
    kind = str(field.get("kind", "")).strip().lower()
    if kind not in FIELD_KINDS:
        raise ConfigurationError(f"{where}.lmi.field.kind must be one of {FIELD_KINDS} (got {kind!r})")

    amplitude = _number(field.get("amplitude_ev_per_angstrom", 0.0), f"{where}.lmi.field.amplitude_ev_per_angstrom")
    if amplitude < 0:
        raise ConfigurationError(
            f"{where}.lmi.field.amplitude_ev_per_angstrom must not be negative; reverse the direction with "
            "`sign: -1` or a reversed `polarization`."
        )
    if kind != "zero" and amplitude == 0:
        raise ConfigurationError(
            f"{where}.lmi.field.amplitude_ev_per_angstrom must be positive for kind {kind!r} "
            "(use kind: zero for the control run)."
        )

    sign = field.get("sign", 1)
    if isinstance(sign, bool) or sign not in (1, -1):
        raise ConfigurationError(f"{where}.lmi.field.sign must be +1 or -1 (got {sign!r})")

    resolved: dict[str, Any] = {
        "kind": kind,
        "amplitude_ev_per_angstrom": amplitude,
        "sign": int(sign),
        "phase_rad": _number(field.get("phase_rad", 0.0), f"{where}.lmi.field.phase_rad"),
    }

    if kind in {"cw", "gaussian_pulse"}:
        if field.get("photon_energy_ev") is None:
            raise ConfigurationError(f"{where}.lmi.field.photon_energy_ev is required for kind {kind!r}")
        photon = _number(field["photon_energy_ev"], f"{where}.lmi.field.photon_energy_ev")
        if photon <= 0:
            raise ConfigurationError(f"{where}.lmi.field.photon_energy_ev must be positive")
        resolved["photon_energy_ev"] = photon
        resolved["angular_frequency_rad_per_fs"] = photon / HBAR_EV_FS
        resolved["optical_period_fs"] = 2.0 * math.pi * HBAR_EV_FS / photon

    if kind == "gaussian_pulse":
        for key in ("fwhm_fs", "t0_fs"):
            if field.get(key) is None:
                raise ConfigurationError(f"{where}.lmi.field.{key} is required for kind 'gaussian_pulse'")
        fwhm = _number(field["fwhm_fs"], f"{where}.lmi.field.fwhm_fs")
        if fwhm <= 0:
            raise ConfigurationError(f"{where}.lmi.field.fwhm_fs must be positive")
        resolved["fwhm_fs"] = fwhm
        resolved["t0_fs"] = _number(field["t0_fs"], f"{where}.lmi.field.t0_fs")

    out["field"] = resolved

    # ---- matrix elements --------------------------------------------------- #
    elements = _mapping(block.get("matrix_elements"), f"{where}.lmi.matrix_elements")
    source = str(elements.get("source", "none")).strip().lower()
    if source not in MATRIX_ELEMENT_SOURCES:
        raise ConfigurationError(
            f"{where}.lmi.matrix_elements.source must be one of {MATRIX_ELEMENT_SOURCES} (got {source!r})"
        )
    if kind != "zero" and source == "none":
        raise ConfigurationError(
            f"{where}.lmi.matrix_elements.source is 'none', but kind {kind!r} needs light-matter matrix "
            "elements between the active KS states (transition dipole for the length gauge, momentum for "
            "the velocity gauge)."
        )
    out["matrix_elements"] = {"source": source, "note": str(elements.get("note", "")).strip()}
    return out


def load_lmi_config(path: str | Path) -> list[dict[str, Any]]:
    """Load and validate every YAML document in an LMI field configuration."""

    target = Path(path).expanduser()
    if not target.is_file():
        raise ConfigurationError(f"LMI field configuration does not exist: {target}")
    try:
        documents = [item for item in yaml.safe_load_all(target.read_text(encoding="utf-8")) if item is not None]
    except yaml.YAMLError as exc:
        raise ConfigurationError(f"Invalid YAML in {target}: {exc}") from exc
    if not documents:
        raise ConfigurationError(f"{target} contains no configuration documents")
    return [
        validate_lmi_config(document, where=f"{target.name}[{index}]") for index, document in enumerate(documents)
    ]


def field_amplitude(config: Mapping[str, Any], time_fs: float) -> float:
    """Evaluate E(t) in eV/Angstrom for a validated configuration.

    A small, fully testable reference implementation of the supported pulse
    shapes. It does **not** drive any dynamics -- it exists so a user can plot
    and sanity-check the E(t) they wrote before handing it to an engine.
    """

    field = config["field"]
    kind = field["kind"]
    if kind == "zero":
        return 0.0
    amplitude = field["sign"] * field["amplitude_ev_per_angstrom"]
    omega = field["angular_frequency_rad_per_fs"]
    phase = field["phase_rad"]
    if kind == "cw":
        return amplitude * math.cos(omega * time_fs + phase)
    # Gaussian envelope on the field, FWHM quoted for the intensity envelope.
    delta = time_fs - field["t0_fs"]
    envelope = math.exp(-4.0 * math.log(2.0) * delta * delta / (field["fwhm_fs"] ** 2))
    return amplitude * envelope * math.cos(omega * delta + phase)


# --------------------------------------------------------------------------- #
# what carries over, and what does not
# --------------------------------------------------------------------------- #
REUSABLE_FROM_EXISTING_WORKFLOW = [
    {"item": "AIMD trajectory (XDATCAR)", "detail": "unchanged -- the classical path is the same"},
    {"item": "snapshot WAVECARs", "detail": "unchanged -- the same zero-field KS states"},
    {"item": "nac/EIGTXT", "detail": "unchanged -- H_0(t) diagonal"},
    {"item": "nac/NATXT", "detail": "unchanged -- the non-adiabatic (nuclear) coupling"},
    {"item": "nac/INICON", "detail": "unchanged -- initial conditions"},
    {"item": "nac/DEPHTIME", "detail": "unchanged for DISH"},
    {"item": "band window (bmin/bmax)", "detail": "the light-matter term must use the SAME active window"},
]

ADDITIONAL_REQUIREMENTS = [
    {
        "item": "light-matter matrix elements",
        "detail": "Per-frame transition dipole <i|r|j> (length gauge) or momentum <i|p|j> (velocity gauge) "
        "between the active KS states. VASP can supply the derivative of the orbitals with respect to k "
        "(WAVEDER, via LOPTICS) or they can be evaluated from the WAVECARs; either way this is an extra "
        "calculation per snapshot that the current pipeline does not perform.",
    },
    {
        "item": "phase and state-ordering consistency",
        "detail": "The matrix elements must follow the same phase convention and band ordering that CA-NAC "
        "applied to NATXT/EIGTXT. A mismatch produces a Hamiltonian that is dimensionally correct and "
        "physically wrong.",
    },
    {
        "item": "a propagator that resolves the field",
        "detail": "The electronic time step must resolve the optical period, not just the nuclear POTIM. "
        "For a 1.6 eV photon the period is about 2.6 fs, so NELM (sub-steps per nuclear step) has to rise "
        "accordingly.",
    },
    {
        "item": "an engine implementing the coupling",
        "detail": "NAMD Launcher does not implement light-matter dynamics and bundles no engine. NAMD-LMI or "
        "an equivalent light-matter-interaction Hamiltonian implementation must supply it.",
    },
    {
        "item": "a zero-field regression",
        "detail": "With E(t) = 0 the pathway must reproduce the existing zero-field result exactly. That is "
        "the first test to run, before any finite field is interpreted.",
    },
]

WORKFLOW = [
    {
        "step": 1,
        "name": "zero-field baseline",
        "detail": "Run the existing VASP -> CA-NAC -> Hefei-NAMD workflow unchanged. This is the reference "
        "everything else is compared against.",
        "artifact": "namd/SHPROP.* (existing)",
    },
    {
        "step": 2,
        "name": "light-matter matrix elements",
        "detail": "Compute per-frame transition dipole or momentum matrix elements over the active band "
        "window, in the same phase/ordering convention as NATXT.",
        "artifact": "lmi/dipole_<frame>.npy (format set by the chosen engine)",
    },
    {
        "step": 3,
        "name": "define E(t)",
        "detail": "Choose the gauge, polarization and pulse shape. `inamd lmi validate` checks the file; "
        "`field_amplitude()` evaluates it so the waveform can be plotted before use.",
        "artifact": "lmi/lmi_field.yaml",
    },
    {
        "step": 4,
        "name": "propagate with H_0(t) + H_field(t)",
        "detail": "Performed by an external light-matter NAMD engine, not by this launcher. Verify the "
        "zero-field limit first.",
        "artifact": "engine-specific",
    },
    {
        "step": 5,
        "name": "compare",
        "detail": "Population dynamics against the zero-field baseline. Do not interpret a DC limit of this "
        "coupling as a device bias -- see the caveat in docs/namd-lmi.md.",
        "artifact": "analysis",
    },
]


# --------------------------------------------------------------------------- #
# commands
# --------------------------------------------------------------------------- #
def status() -> dict[str, Any]:
    probes = {name: find_spec(name) is not None for name in ("numpy", "ase", "vaspwfc")}
    return {
        "stage": STAGE,
        "implemented": False,
        "support_level": "research-preview",
        "note": (
            "RESEARCH PREVIEW only. NAMD Launcher implements no light-matter dynamics and bundles no "
            "engine. This pathway is documented and schema-checked so it can be scoped; see "
            "docs/namd-lmi.md and docs/external_fields.md."
        ),
        "pathway": "C -- time-dependent field coupling in the NAMD Hamiltonian",
        "not_to_be_confused_with": (
            "pathway B (`inamd efield`), which recomputes KS states under a STATIC slab potential. "
            "The two are not interchangeable."
        ),
        "engine": (
            "NAMD-LMI or an equivalent light-matter-interaction Hamiltonian implementation, supplied by the "
            "user. NAMD Launcher does not resolve, download or verify one."
        ),
        "dependencies_present": probes,
        "schema_version": LMI_SCHEMA_VERSION,
        "gauges": list(LMI_GAUGES),
        "field_kinds": list(FIELD_KINDS),
    }


def plan(campaign: Campaign | None) -> dict[str, Any]:
    payload: dict[str, Any] = {
        "stage": STAGE,
        "implemented": False,
        "support_level": "research-preview",
        "hamiltonian": "H(t) = H_0(t) + H_field(t)",
        "workflow": WORKFLOW,
        "reusable_from_existing_workflow": REUSABLE_FROM_EXISTING_WORKFLOW,
        "additional_requirements": ADDITIONAL_REQUIREMENTS,
        "dc_caveat": (
            "A constant (DC) field applied through this time-dependent coupling must NOT be advertised as "
            "equivalent to a device bias without further validation: the coupling is built for an "
            "oscillatory perturbation of fixed KS states, and it does not repolarise the states or "
            "establish the electrostatic profile that a real bias imposes on a slab."
        ),
    }
    if campaign is not None:
        payload["campaign"] = str(campaign.path)
        payload["band_window"] = {"bmin": campaign.nac.get("bmin"), "bmax": campaign.nac.get("bmax")}
        payload["nuclear_potim_fs"] = campaign.snapshots.get("potim")
        payload["static_field_pathway_configured"] = campaign.field_mode != "none"
    return payload


def export(campaign: Campaign, *, force: bool = False) -> dict[str, Any]:
    """Write the stub config + design note so the pathway can be scoped."""

    out_root = campaign.stage_dir(STAGE)
    config_path = out_root / DEFAULT_CONFIG_NAME
    design_path = out_root / "DESIGN.md"
    manifest_path = out_root / "lmi_manifest.json"
    for path in (config_path, design_path, manifest_path):
        if path.exists() and not force:
            raise SafetyError(f"{path} already exists; re-run with --force.")
    out_root.mkdir(parents=True, exist_ok=True)

    template = resources.files("namd_launcher").joinpath(f"templates/{DEFAULT_CONFIG_NAME}").read_text(
        encoding="utf-8"
    )
    config_path.write_text(template, encoding="utf-8")
    examples = load_lmi_config(config_path)

    design_path.write_text(design_note(campaign, examples), encoding="utf-8")
    manifest = {
        "format": "namdforge-lmi-manifest",
        "schema_version": 1,
        "implemented": False,
        "support_level": "research-preview",
        "campaign": str(campaign.path),
        "config": str(config_path),
        "design": str(design_path),
        "examples": [
            {"name": item["name"], "kind": item["field"]["kind"], "sign": item["field"]["sign"]} for item in examples
        ],
        "reusable_from_existing_workflow": REUSABLE_FROM_EXISTING_WORKFLOW,
        "additional_requirements": ADDITIONAL_REQUIREMENTS,
        "workflow": WORKFLOW,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    StateStore(campaign.root).event("lmi.export", examples=len(examples), implemented=False)
    return {
        "mode": "exported",
        "implemented": False,
        "support_level": "research-preview",
        "config": str(config_path),
        "design": str(design_path),
        "manifest": str(manifest_path),
        "examples": [item["name"] for item in examples],
    }


def design_note(campaign: Campaign, examples: list[dict[str, Any]]) -> str:
    """The per-campaign design note written by ``export``."""

    rows = "\n".join(
        f"| {item['name']} | {item['field']['kind']} | {item['field']['amplitude_ev_per_angstrom']} | "
        f"{item['field']['sign']:+d} | {item['matrix_elements']['source']} |"
        for item in examples
    )
    reuse = "\n".join(f"- **{item['item']}** -- {item['detail']}" for item in REUSABLE_FROM_EXISTING_WORKFLOW)
    extra = "\n".join(f"- **{item['item']}** -- {item['detail']}" for item in ADDITIONAL_REQUIREMENTS)
    return f"""# NAMD-LMI design note -- {campaign.name}

> **RESEARCH PREVIEW.** Nothing in this pathway is implemented or run by NAMD
> Launcher. This note plus `{DEFAULT_CONFIG_NAME}` exist so the work can be
> scoped without half-building it into the production launcher.

## What this pathway is

Pathway **C** of [`docs/external_fields.md`](../docs/external_fields.md): a
time-dependent external-field coupling added to the NAMD Hamiltonian,

    H(t) = H_0(t) + H_field(t)

`H_0(t)` is exactly the Hamiltonian the existing workflow already builds -- KS
eigenvalues on the diagonal (`EIGTXT`) and non-adiabatic couplings off it
(`NATXT`), along the classical nuclear path. `H_field(t)` adds the coupling to
an external electromagnetic field, in one of two gauges:

- **length gauge** -- `H_field,ij(t) = -e E(t) . <i|r|j>`, needing transition
  dipole matrix elements. Note that the position operator is ill-defined under
  periodic boundary conditions; practical implementations evaluate the dipole
  from the momentum matrix elements or from the k-derivative of the orbitals
  rather than from `r` directly.
- **velocity gauge** -- `H_field,ij(t) = (e/m) A(t) . <i|p|j>`, needing momentum
  matrix elements, with `A(t)` the vector potential of the same field.

**This is not pathway B.** Pathway B (`inamd efield`) recomputes every KS state
under a static slab potential, so the orbitals themselves are repolarised by
the field. Pathway C leaves the zero-field KS states untouched and couples them
through a time-dependent term. Different approximations, different questions.
They are **not interchangeable**.

## Reusable from the existing VASP / Hefei-NAMD workflow

{reuse}

## Additionally required

{extra}

## Example configurations in `{DEFAULT_CONFIG_NAME}`

| name | kind | amplitude (eV/A) | sign | matrix elements |
|---|---|---|---|---|
{rows}

`inamd lmi validate` parses and checks them; `namd_launcher.lmi.field_amplitude`
evaluates `E(t)` so the waveform can be plotted before it is used.

## The DC caveat

A constant (DC) field expressed through this coupling **must not** be
advertised as equivalent to a device bias without further validation. The
coupling perturbs fixed KS states; it does not repolarise them, and it does not
establish the electrostatic profile a real bias imposes across a slab. If a
static interfacial bias is the question, pathway B is the closer model -- and
even that is not a device-level transport simulation.

## Status

Not implemented. No engine is bundled, resolved or verified by NAMD Launcher.
"""


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _cmd(args: argparse.Namespace) -> int:
    command = args.lmi_command
    if command == "status":
        _json(status())
        return 0

    campaign: Campaign | None = None
    try:
        campaign = load_campaign(args.campaign)
    except Exception:  # noqa: BLE001 -- status/plan/validate work without a campaign
        if command == "export":
            raise

    if command == "plan":
        _json(plan(campaign))
        return 0
    if command == "validate":
        if args.config:
            path = Path(args.config)
        elif campaign is not None:
            path = campaign.stage_dir(STAGE) / DEFAULT_CONFIG_NAME
        else:
            raise SafetyError("Pass --config PATH (no campaign was loadable here).")
        configs = load_lmi_config(path)
        _json(
            {
                "stage": STAGE,
                "implemented": False,
                "config": str(path),
                "documents": len(configs),
                "valid": True,
                "configurations": configs,
            }
        )
        return 0

    _json(export(campaign, force=args.force))
    return 0


@register
def _register(commands: Any, add_campaign_option: Any) -> None:
    parser = commands.add_parser(
        STAGE,
        help="research preview: time-dependent external-field (light-matter) NAMD pathway",
    )
    sub = parser.add_subparsers(dest="lmi_command", required=True)

    st = sub.add_parser("status", help="Report implementation state and probe dependencies")
    st.set_defaults(func=_cmd)

    pl = sub.add_parser("plan", help="Print the pathway, what is reusable, and what is additionally required")
    add_campaign_option(pl)
    pl.set_defaults(func=_cmd)

    va = sub.add_parser("validate", help="Validate an LMI field configuration file")
    add_campaign_option(va)
    va.add_argument("--config", help=f"path to the field config (default: lmi/{DEFAULT_CONFIG_NAME})")
    va.set_defaults(func=_cmd)

    ex = sub.add_parser("export", help="Write the stub field config + design note")
    add_campaign_option(ex)
    ex.add_argument("--force", action="store_true")
    ex.set_defaults(func=_cmd)
