"""Pathway C -- the NAMD-LMI time-dependent field design stub.

Everything here is schema and separation: the pathway is deliberately not
implemented, so the tests check that it says so, that its configuration schema
is strict, that the three worked examples parse, and above all that it shares
no state with pathway B or with the production DAG.
"""

from __future__ import annotations

import copy
import math
from pathlib import Path

import pytest
import yaml

from namd_launcher.config import load_campaign
from namd_launcher.errors import ConfigurationError, SafetyError
from namd_launcher.lmi import (
    DEFAULT_CONFIG_NAME,
    FIELD_KINDS,
    HBAR_EV_FS,
    LMI_GAUGES,
    export,
    field_amplitude,
    load_lmi_config,
    plan,
    status,
    validate_lmi_config,
)

from ._helpers import make_xdatcar

TEMPLATE = Path(__file__).resolve().parents[1] / "src" / "namd_launcher" / "templates" / DEFAULT_CONFIG_NAME

VALID = {
    "schema_version": 1,
    "lmi": {
        "name": "t",
        "enabled": False,
        "gauge": "length",
        "polarization": [0.0, 0.0, 1.0],
        "field": {
            "kind": "gaussian_pulse",
            "amplitude_ev_per_angstrom": 0.005,
            "photon_energy_ev": 1.6,
            "fwhm_fs": 20.0,
            "t0_fs": 50.0,
            "sign": 1,
        },
        "matrix_elements": {"source": "waveder"},
    },
}


def mutated(mutate) -> dict:
    document = copy.deepcopy(VALID)
    mutate(document)
    return document


@pytest.fixture
def campaign(campaign_dir: Path):
    make_xdatcar(campaign_dir / "traj" / "XDATCAR_FINAL", frames=8, n=2)
    return load_campaign(campaign_dir / "namd_campaign.yaml")


# --------------------------------------------------------------------------- #
# the shipped examples
# --------------------------------------------------------------------------- #
def test_template_ships_three_worked_examples() -> None:
    configs = load_lmi_config(TEMPLATE)
    assert len(configs) == 3
    kinds = [config["field"]["kind"] for config in configs]
    assert kinds[0] == "zero", "example 1 must be the zero-field control"
    assert kinds[1] != "zero", "example 2 must be a finite time-dependent field"
    assert kinds[2] == kinds[1], "example 3 must differ from example 2 only in direction"


def test_reversed_example_is_the_finite_one_with_the_direction_flipped() -> None:
    _, forward, reversed_ = load_lmi_config(TEMPLATE)
    assert reversed_["field"]["sign"] == -forward["field"]["sign"]
    for key in ("kind", "amplitude_ev_per_angstrom", "photon_energy_ev", "fwhm_fs", "t0_fs"):
        assert reversed_["field"][key] == forward["field"][key]


def test_every_shipped_example_is_disabled_by_default() -> None:
    for config in load_lmi_config(TEMPLATE):
        assert config["enabled"] is False, "the opt-in boundary must default to off"


def test_template_is_valid_yaml_documents() -> None:
    documents = list(yaml.safe_load_all(TEMPLATE.read_text(encoding="utf-8")))
    assert len([d for d in documents if d]) == 3


# --------------------------------------------------------------------------- #
# E(t)
# --------------------------------------------------------------------------- #
def test_zero_field_is_identically_zero() -> None:
    zero = load_lmi_config(TEMPLATE)[0]
    for time in (0.0, 12.3, 500.0):
        assert field_amplitude(zero, time) == 0.0


def test_pulse_peaks_at_its_centre() -> None:
    pulse = load_lmi_config(TEMPLATE)[1]
    peak = pulse["field"]["amplitude_ev_per_angstrom"]
    assert field_amplitude(pulse, pulse["field"]["t0_fs"]) == pytest.approx(peak)
    far = pulse["field"]["t0_fs"] + 10 * pulse["field"]["fwhm_fs"]
    assert abs(field_amplitude(pulse, far)) < 1e-12


def test_reversing_the_sign_negates_the_waveform() -> None:
    _, forward, reversed_ = load_lmi_config(TEMPLATE)
    for time in (0.0, 13.7, 50.0, 88.0, 150.0):
        assert field_amplitude(forward, time) == pytest.approx(-field_amplitude(reversed_, time), abs=1e-15)


def test_cw_field_oscillates_at_the_photon_frequency() -> None:
    config = validate_lmi_config(
        mutated(
            lambda d: d["lmi"].__setitem__(
                "field",
                {"kind": "cw", "amplitude_ev_per_angstrom": 0.01, "photon_energy_ev": 2.0, "sign": 1},
            )
        )
    )
    period = config["field"]["optical_period_fs"]
    assert period == pytest.approx(2 * math.pi * HBAR_EV_FS / 2.0)
    assert field_amplitude(config, 0.0) == pytest.approx(0.01)
    assert field_amplitude(config, period) == pytest.approx(0.01)
    assert field_amplitude(config, period / 2) == pytest.approx(-0.01)


def test_optical_period_is_reported_so_the_time_step_can_be_checked() -> None:
    pulse = load_lmi_config(TEMPLATE)[1]
    assert 0 < pulse["field"]["optical_period_fs"] < 10
    assert pulse["field"]["angular_frequency_rad_per_fs"] > 0


# --------------------------------------------------------------------------- #
# schema rejections
# --------------------------------------------------------------------------- #
def test_accepts_the_valid_document() -> None:
    config = validate_lmi_config(VALID)
    assert config["gauge"] in LMI_GAUGES
    assert config["field"]["kind"] in FIELD_KINDS
    assert config["polarization_unit"] == [0.0, 0.0, 1.0]


@pytest.mark.parametrize(
    "label,mutate,message",
    [
        ("schema version", lambda d: d.__setitem__("schema_version", 2), "schema_version"),
        ("missing version", lambda d: d.pop("schema_version"), "schema_version is required"),
        ("empty lmi block", lambda d: d.__setitem__("lmi", {}), "`lmi:` block is required"),
        ("unknown kind", lambda d: d["lmi"]["field"].__setitem__("kind", "sawtooth"), "field.kind"),
        (
            "negative amplitude",
            lambda d: d["lmi"]["field"].__setitem__("amplitude_ev_per_angstrom", -0.1),
            "must not be negative",
        ),
        (
            "zero amplitude for a finite field",
            lambda d: d["lmi"]["field"].__setitem__("amplitude_ev_per_angstrom", 0.0),
            "must be positive",
        ),
        ("missing photon energy", lambda d: d["lmi"]["field"].pop("photon_energy_ev"), "photon_energy_ev"),
        ("non-positive photon energy", lambda d: d["lmi"]["field"].__setitem__("photon_energy_ev", 0), "positive"),
        ("missing fwhm", lambda d: d["lmi"]["field"].pop("fwhm_fs"), "fwhm_fs"),
        ("missing t0", lambda d: d["lmi"]["field"].pop("t0_fs"), "t0_fs"),
        ("zero polarization", lambda d: d["lmi"].__setitem__("polarization", [0, 0, 0]), "non-zero vector"),
        ("short polarization", lambda d: d["lmi"].__setitem__("polarization", [1, 0]), "three numbers"),
        ("bad sign", lambda d: d["lmi"]["field"].__setitem__("sign", 2), "must be \\+1 or -1"),
        ("bad gauge", lambda d: d["lmi"].__setitem__("gauge", "acceleration"), "gauge must be one of"),
        (
            "no matrix elements for a finite field",
            lambda d: d["lmi"]["matrix_elements"].__setitem__("source", "none"),
            "needs light-matter matrix elements",
        ),
        (
            "unknown matrix element source",
            lambda d: d["lmi"]["matrix_elements"].__setitem__("source", "guess"),
            "source must be one of",
        ),
    ],
)
def test_rejects_invalid_configurations(label: str, mutate, message: str) -> None:
    with pytest.raises(ConfigurationError, match=message):
        validate_lmi_config(mutated(mutate))
    del label


def test_zero_field_does_not_require_matrix_elements() -> None:
    config = validate_lmi_config(
        mutated(
            lambda d: (
                d["lmi"].__setitem__("field", {"kind": "zero", "amplitude_ev_per_angstrom": 0.0, "sign": 1}),
                d["lmi"].__setitem__("matrix_elements", {"source": "none"}),
            )
        )
    )
    assert config["field"]["kind"] == "zero"


def test_missing_file_is_reported_clearly(tmp_path: Path) -> None:
    with pytest.raises(ConfigurationError, match="does not exist"):
        load_lmi_config(tmp_path / "nope.yaml")


# --------------------------------------------------------------------------- #
# commands
# --------------------------------------------------------------------------- #
def test_status_is_explicit_about_not_being_implemented() -> None:
    report = status()
    assert report["implemented"] is False
    assert report["support_level"] == "research-preview"
    assert "not interchangeable" in report["not_to_be_confused_with"]


def test_plan_separates_reuse_from_additional_requirements(campaign) -> None:
    payload = plan(campaign)
    assert payload["implemented"] is False
    assert payload["hamiltonian"] == "H(t) = H_0(t) + H_field(t)"
    reusable = {item["item"] for item in payload["reusable_from_existing_workflow"]}
    assert {"nac/EIGTXT", "nac/NATXT", "nac/INICON"} <= reusable
    extra = " ".join(item["item"] for item in payload["additional_requirements"])
    assert "matrix elements" in extra
    assert "device bias" in payload["dc_caveat"]


def test_plan_works_without_a_campaign() -> None:
    payload = plan(None)
    assert payload["implemented"] is False
    assert "campaign" not in payload


def test_export_writes_the_stub_config_and_design_note(campaign) -> None:
    result = export(campaign)
    assert result["implemented"] is False
    config = Path(result["config"])
    design = Path(result["design"])
    assert config.is_file() and design.is_file()
    assert len(load_lmi_config(config)) == 3

    text = design.read_text(encoding="utf-8")
    assert "H(t) = H_0(t) + H_field(t)" in text
    assert "not interchangeable" in text
    assert "RESEARCH PREVIEW" in text
    assert "device bias" in text


def test_export_refuses_to_overwrite(campaign) -> None:
    export(campaign)
    with pytest.raises(SafetyError, match="already exists"):
        export(campaign)
    export(campaign, force=True)


# --------------------------------------------------------------------------- #
# separation from pathway B
# --------------------------------------------------------------------------- #
def test_lmi_never_reads_the_static_field_block(campaign_dir: Path) -> None:
    """Pathway C must not be configured by pathway B's campaign block."""

    make_xdatcar(campaign_dir / "traj" / "XDATCAR_FINAL", frames=8, n=2)
    path = campaign_dir / "namd_campaign.yaml"
    path.write_text(
        path.read_text(encoding="utf-8")
        + "external_field:\n  mode: static_vasp\n  vacuum_axis: z\n  efield: 0.01\n",
        encoding="utf-8",
    )
    loaded = load_campaign(path)
    payload = plan(loaded)
    # It may *report* that the static pathway is configured, but it must not
    # inherit any of its parameters.
    assert payload["static_field_pathway_configured"] is True
    blob = str(payload)
    assert "vacuum_axis" not in blob
    assert "efield" not in blob.replace("external_field", "")


def test_export_does_not_touch_the_efield_tree(campaign) -> None:
    export(campaign)
    assert not (Path(campaign.root) / "efield").exists()
