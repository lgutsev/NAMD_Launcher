"""The zero-field default must be indistinguishable from the pre-field launcher.

The external-field pathways are opt-in future-testing capabilities. A campaign
with no ``external_field:`` block must behave *exactly* as it did before they
existed: same plan, same audit, same files, same INCARs. These expectations are
pinned as explicit literals rather than derived from the code, so that a future
change which quietly leaks field state into the default path fails here instead
of being absorbed.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from namd_launcher.audit import campaign_audit
from namd_launcher.config import load_campaign
from namd_launcher.errors import SafetyError
from namd_launcher.pipeline import build_plan
from namd_launcher.snapshots import prepare_snapshots

from ._helpers import make_xdatcar, run_cli

# Pinned: the plan keys the launcher emitted before the external-field work.
BASELINE_PLAN_KEYS = {
    "campaign_file",
    "compat",
    "jobs",
    "nac_engine",
    "namd_algo",
    "namd_branch",
    "namdforge_version",
    "profile",
    "project",
    "scheduler",
    "schema_version",
    "source",
    "stages",
}

# Pinned: the stage rollup the launcher emitted before the external-field work.
BASELINE_STAGES = [
    "snapshots",
    "waverun",
    "ksplot",
    "nac",
    "dephase",
    "inicon",
    "hefei",
    "shprop",
]

FIELD_TAGS = ("EFIELD", "LDIPOL", "IDIPOL", "DIPOL", "LVHAR")


@pytest.fixture
def zero_field(campaign_dir: Path) -> Path:
    """The stock fixture campaign -- no ``external_field:`` key anywhere."""

    make_xdatcar(campaign_dir / "traj" / "XDATCAR_FINAL", frames=8, n=2)
    (campaign_dir / "KPOINTS").write_text("k\n", encoding="utf-8")
    (campaign_dir / "POTCAR").write_text("p\n", encoding="utf-8")
    assert "external_field" not in (campaign_dir / "namd_campaign.yaml").read_text(encoding="utf-8")
    return campaign_dir


def test_absent_block_normalises_to_none(zero_field: Path) -> None:
    campaign = load_campaign(zero_field / "namd_campaign.yaml")
    assert campaign.external_field == {"mode": "none"}
    assert campaign.field_mode == "none"


def test_mode_none_block_is_completely_inert(zero_field: Path) -> None:
    """An explicit ``mode: none`` must not half-apply anything else in the block."""

    path = zero_field / "namd_campaign.yaml"
    path.write_text(
        path.read_text(encoding="utf-8")
        + "external_field:\n  mode: none\n  vacuum_axis: x\n  efield: 0.02\n",
        encoding="utf-8",
    )
    campaign = load_campaign(path)
    assert campaign.external_field == {"mode": "none"}
    assert set(build_plan(campaign)) == BASELINE_PLAN_KEYS


def test_build_plan_keys_are_exactly_the_baseline(zero_field: Path) -> None:
    campaign = load_campaign(zero_field / "namd_campaign.yaml")
    plan = build_plan(campaign)
    assert set(plan) == BASELINE_PLAN_KEYS
    assert "external_field" not in plan
    assert [stage["stage"] for stage in plan["stages"]] == BASELINE_STAGES


def test_campaign_audit_stage_list_is_exactly_the_baseline(zero_field: Path) -> None:
    campaign = load_campaign(zero_field / "namd_campaign.yaml")
    report = campaign_audit(campaign)
    assert [stage["stage"] for stage in report["stages"]] == BASELINE_STAGES
    assert "efield" not in {stage["stage"] for stage in report["stages"]}
    assert "lmi" not in {stage["stage"] for stage in report["stages"]}


def test_no_field_directories_are_created(zero_field: Path) -> None:
    """Preparing and auditing a zero-field campaign must not create efield/ or lmi/."""

    campaign = load_campaign(zero_field / "namd_campaign.yaml")
    prepare_snapshots(campaign)
    campaign_audit(campaign)
    build_plan(campaign)
    assert not (zero_field / "efield").exists()
    assert not (zero_field / "lmi").exists()


def test_staged_incar_carries_no_field_tags(zero_field: Path) -> None:
    campaign = load_campaign(zero_field / "namd_campaign.yaml")
    prepare_snapshots(campaign)
    text = (zero_field / "snapshots" / "INCAR").read_text(encoding="utf-8").upper()
    for tag in FIELD_TAGS:
        assert tag not in text, f"{tag} leaked into a zero-field INCAR"
    for folder in ("001", "002", "003"):
        linked = (zero_field / "snapshots" / folder / "INCAR").read_text(encoding="utf-8").upper()
        for tag in FIELD_TAGS:
            assert tag not in linked


def test_cli_plan_emits_one_json_object_with_no_field_keys(zero_field: Path) -> None:
    code, payload, stderr = run_cli(["plan"], cwd=zero_field)
    assert code == 0, stderr
    assert set(payload) == BASELINE_PLAN_KEYS
    assert "_raw" not in payload  # stdout parsed as exactly one JSON object
    assert "external_field" not in json.dumps(payload)


def test_efield_stage_refuses_when_no_field_is_configured(zero_field: Path) -> None:
    """The optional stage exists, but says so plainly rather than inventing a default."""

    from namd_launcher.efield import audit_efield, plan_efield

    campaign = load_campaign(zero_field / "namd_campaign.yaml")
    with pytest.raises(SafetyError, match="No external field is configured"):
        plan_efield(campaign)
    audit = audit_efield(campaign)
    assert audit["status"] == "PENDING"
    assert not (zero_field / "efield").exists()


def test_optional_stage_modules_do_not_disturb_the_parser() -> None:
    """Registering efield/lmi must not change the existing subcommands."""

    from namd_launcher.cli import build_parser

    parser = build_parser()
    action = next(a for a in parser._actions if a.__class__.__name__ == "_SubParsersAction")
    for name in ("init", "plan", "snapshots", "waverun", "nac", "hefei", "shprop", "audit", "status", "run"):
        assert name in action.choices
