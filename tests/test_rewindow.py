"""inamd nac rewindow: a new band window from stored CA-NAC caches (combine only)."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

from namd_launcher.config import load_campaign
from namd_launcher.errors import SafetyError
from namd_launcher.rewindow import combine_only, rewindow, verify_rewindow
from namd_launcher.snapshots import prepare_snapshots

from ._helpers import make_xdatcar, run_cli

CACHES = ("nac_ps.npy", "eig_ps.npy", "tdolap_2_6_1_1_ps.npy")  # conftest: stored 2..6, ikpt 1, ispin 1


def _copy_link(source: Path, target: Path) -> None:
    """Stand-in for a directory symlink where the OS refuses them: a copy (the source stays untouched)."""

    shutil.copytree(source, target)


@pytest.fixture
def source(campaign_dir: Path) -> Path:
    make_xdatcar(campaign_dir / "traj" / "XDATCAR_FINAL", frames=6, n=2)
    (campaign_dir / "KPOINTS").write_text("k\n", encoding="utf-8")
    (campaign_dir / "POTCAR").write_text("p\n", encoding="utf-8")
    prepare_snapshots(load_campaign(campaign_dir / "namd_campaign.yaml"))
    for k in (1, 2):  # frames 1..NSW-1 carry the pair caches
        for name in CACHES:
            (campaign_dir / "snapshots" / f"{k:03d}" / name).write_bytes(f"{k}{name}".encode())
    return campaign_dir


def _target(source: Path, tmp_path: Path, *, bmin: int = 3, bmax: int = 5, stored: str = "bmin_stored: 2") -> Path:
    root = tmp_path / "b4"
    root.mkdir()
    shutil.copytree(source / "profiles", root / "profiles")
    text = (source / "namd_campaign.yaml").read_text(encoding="utf-8")
    assert text.count("  bmin: 4\n  bmax: 5\n") == 2  # nac: and namd: move together
    text = text.replace("  bmin: 4\n  bmax: 5\n", f"  bmin: {bmin}\n  bmax: {bmax}\n")
    (root / "namd_campaign.yaml").write_text(text.replace("bmin_stored: 2", stored, 1), encoding="utf-8")
    return root


def test_combine_only() -> None:
    text = "a\nskip_TDolap_calc = False\nskip_NAC_calc = False\nb\n"
    assert combine_only(text) == "a\nskip_TDolap_calc = True\nskip_NAC_calc = True\nb\n"
    with pytest.raises(SafetyError, match="expected 1"):
        combine_only("skip_TDolap_calc = False\n")


def test_rewindow_prepares_combine_only_and_verifies(source: Path, tmp_path: Path) -> None:
    target = _target(source, tmp_path)
    campaign = load_campaign(target / "namd_campaign.yaml")
    r = rewindow(campaign, source, linker=_copy_link)
    assert r["window"] == [3, 5] and r["source_window"] == [4, 5] and r["frames_with_caches"] == 2
    assert r["cache_files"] == 6
    text = (target / "snapshots" / "input.py").read_text(encoding="utf-8")
    assert "skip_TDolap_calc = True" in text and "skip_NAC_calc = True" in text
    assert "bmin    = 3" in text and "bmin_stored = 2" in text
    assert (target / "snapshots" / "snapshots_manifest.json").is_file()
    assert sorted(p.name for p in (target / "snapshots").iterdir() if p.is_dir()) == ["001", "002", "003"]
    assert json.loads((target / "nac" / "rewindow.json").read_text(encoding="utf-8"))["cache_hash_before"]

    assert verify_rewindow(campaign)["status"] == "FAIL"  # CA-NAC has not written CAnac_3_5_* yet
    (target / "snapshots" / "CAnac_3_5_re.txt").write_text("0\n", encoding="utf-8")
    ok = verify_rewindow(campaign)
    assert ok["status"] == "PASS"

    (source / "snapshots" / "001" / "nac_ps.npy").write_bytes(b"changed")
    changed = verify_rewindow(campaign)
    assert {c["check"]: c["status"] for c in changed["checks"]}["source caches unchanged"] == "FAIL"

    with pytest.raises(SafetyError, match="never overwritten"):
        rewindow(campaign, source, linker=_copy_link)


def test_rewindow_refusals(source: Path, tmp_path: Path) -> None:
    (tmp_path / "a").mkdir()
    same = load_campaign(_target(source, tmp_path / "a", bmin=4) / "namd_campaign.yaml")
    with pytest.raises(SafetyError, match="equals"):
        rewindow(same, source, linker=_copy_link)

    (tmp_path / "b").mkdir()
    edge = load_campaign(_target(source, tmp_path / "b", bmin=2) / "namd_campaign.yaml")
    with pytest.raises(SafetyError, match="strictly inside"):
        rewindow(edge, source, linker=_copy_link)

    (tmp_path / "c").mkdir()
    other = load_campaign(_target(source, tmp_path / "c", stored="bmin_stored: 1") / "namd_campaign.yaml")
    with pytest.raises(SafetyError, match="bmin_stored"):
        rewindow(other, source, linker=_copy_link)

    (tmp_path / "d").mkdir()
    (source / "snapshots" / "002" / "eig_ps.npy").unlink()
    fine = load_campaign(_target(source, tmp_path / "d") / "namd_campaign.yaml")
    with pytest.raises(SafetyError, match="lack the CA-NAC caches"):
        rewindow(fine, source, linker=_copy_link)
    assert not (tmp_path / "d" / "b4" / "snapshots").exists()


def test_rewindow_cli_verify_needs_record(source: Path, tmp_path: Path) -> None:
    target = _target(source, tmp_path)
    code, _, err = run_cli(["nac", "rewindow", "--verify"], cwd=target)
    assert code == 2 and "rewindow --from" in err
    code, _, err = run_cli(["nac", "rewindow"], cwd=target)
    assert code == 2 and "--from" in err
