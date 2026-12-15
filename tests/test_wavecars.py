"""inamd wavecars remove: gated, logged WAVECAR removal."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from namd_launcher.config import load_campaign
from namd_launcher.errors import SafetyError
from namd_launcher.wavecars import remove_wavecars

from ._helpers import run_cli

CACHES = ("nac_ps.npy", "eig_ps.npy", "tdolap_2_6_1_1_ps.npy")


def _setup(root: Path, status: str = "PASS", caches: bool = True) -> str:
    snap = root / "snapshots"
    for k in (1, 2, 3):  # conftest NSW = 3
        d = snap / f"{k:03d}"
        d.mkdir(parents=True)
        (d / "WAVECAR").write_bytes(bytes([k]) * 100)
        if caches and k < 3:
            for name in CACHES:
                (d / name).write_bytes(b"c")
    (root / "nac").mkdir()
    report = root / "nac" / "check_nac.json"
    report.write_text(json.dumps({"status": status}), encoding="utf-8")
    return hashlib.sha256(report.read_bytes()).hexdigest()


def test_dry_run_then_execute(campaign_dir: Path) -> None:
    _setup(campaign_dir)
    campaign = load_campaign(campaign_dir / "namd_campaign.yaml")
    dry = remove_wavecars(campaign)
    assert dry["mode"] == "dry-run" and dry["wavecars"] == 3 and dry["bytes"] == 300
    assert (campaign_dir / "snapshots" / "001" / "WAVECAR").exists()

    r = remove_wavecars(campaign, execute=True)
    assert r["removed_now"] == 3 and r["logged"] == 3
    assert not list((campaign_dir / "snapshots").rglob("WAVECAR"))
    rows = (campaign_dir / "WAVECAR_REMOVAL.tsv").read_text(encoding="utf-8").splitlines()
    assert rows[0] == "folder\tbytes\tsha256\tremoved_utc"
    assert rows[1].split("\t")[:3] == ["001", "100", hashlib.sha256(b"\1" * 100).hexdigest()]
    assert "removed_now 3" in (campaign_dir / "WAVECARS_REMOVED").read_text(encoding="utf-8")
    assert (campaign_dir / "snapshots" / "001" / "nac_ps.npy").exists()  # caches untouched

    again = remove_wavecars(campaign, execute=True)
    assert again["removed_now"] == 0 and again["logged"] == 3  # the log is appended, never rewritten


def test_gate_on_check_nac(campaign_dir: Path) -> None:
    digest = _setup(campaign_dir, status="WARN")
    campaign = load_campaign(campaign_dir / "namd_campaign.yaml")
    with pytest.raises(SafetyError, match="WAVECARs are kept"):
        remove_wavecars(campaign, execute=True)
    tsv = campaign_dir / "ACCEPTED_CHECKS.tsv"
    tsv.write_text(f"nac\t{digest}\tPI read the spikes\n", encoding="utf-8")
    r = remove_wavecars(campaign, accepted=tsv, execute=True)
    assert r["gate"]["status"] == "ACCEPTED" and r["removed_now"] == 3


def test_refuses_without_caches(campaign_dir: Path) -> None:
    _setup(campaign_dir, caches=False)
    with pytest.raises(SafetyError, match="lack the CA-NAC caches"):
        remove_wavecars(load_campaign(campaign_dir / "namd_campaign.yaml"), execute=True)
    assert len(list((campaign_dir / "snapshots").rglob("WAVECAR"))) == 3
    assert not (campaign_dir / "WAVECAR_REMOVAL.tsv").exists()


def test_refuses_without_report_and_cli_dry_run(campaign_dir: Path) -> None:
    with pytest.raises(SafetyError, match="no report"):
        remove_wavecars(load_campaign(campaign_dir / "namd_campaign.yaml"))
    _setup(campaign_dir)
    code, payload, _ = run_cli(["wavecars", "remove"], cwd=campaign_dir)
    assert code == 0 and payload["mode"] == "dry-run" and payload["wavecars"] == 3
    assert len(list((campaign_dir / "snapshots").rglob("WAVECAR"))) == 3
