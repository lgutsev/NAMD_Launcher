"""inamd check scf / inicon / accepted: the gates between package stages."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from namd_launcher.config import load_campaign
from namd_launcher.errors import SafetyError
from namd_launcher.gates import check_accepted, check_inicon, check_scf, inicon_defaults

from ._desk_fixtures import write_scf_frames
from ._helpers import run_cli


def _statuses(report: dict) -> dict[str, str]:
    return {c["check"]: c["status"] for c in report["checks"]}


# --------------------------------------------------------------------------- #
# scf
# --------------------------------------------------------------------------- #
def test_check_scf_pass_and_fail(tmp_path: Path) -> None:
    snap = write_scf_frames(tmp_path / "snapshots", vbm=4)
    ok = check_scf(snap, first=1, last=2, vbm=4, nelect=8)
    assert ok["status"] == "PASS" and set(_statuses(ok).values()) == {"PASS"}

    bad = check_scf(snap, first=1, last=4, vbm=4, nelect=8)
    assert bad["status"] == "FAIL" and _statuses(bad)["converged"] == "FAIL"
    assert _statuses(bad)["NELECT"] == "PASS"  # judged on the converged frames

    wrong = check_scf(snap, first=1, last=2, vbm=4, nelect=10)
    assert _statuses(wrong)["NELECT"] == "FAIL"
    shifted = check_scf(snap, first=1, last=2, vbm=3, nelect=8)
    assert _statuses(shifted)["VBM occupied, CBM empty"] == "FAIL"


def test_check_scf_writes_summary_once(tmp_path: Path) -> None:
    snap = write_scf_frames(tmp_path / "snapshots", vbm=4)
    r = check_scf(snap, first=1, last=2, vbm=4, nelect=8, summary_out=tmp_path / "s.json")
    assert json.loads((tmp_path / "s.json").read_text(encoding="utf-8"))["summary"] == r["summary"]
    with pytest.raises(SafetyError):
        check_scf(snap, first=1, last=2, vbm=4, nelect=8, summary_out=tmp_path / "s.json")


def test_check_scf_cli(tmp_path: Path) -> None:
    snap = write_scf_frames(tmp_path / "snapshots", vbm=4)
    base = ["check", "scf", "--snapshots", str(snap), "--vbm", "4", "--first", "1"]
    code, payload, _ = run_cli([*base, "--last", "2", "--out", "r.json"], cwd=tmp_path)
    assert code == 0 and payload["status"] == "PASS"  # NELECT defaults to 2 x VBM
    assert json.loads((tmp_path / "r.json").read_text(encoding="utf-8"))["status"] == "PASS"
    code, payload, _ = run_cli([*base, "--last", "3"], cwd=tmp_path)
    assert code == 3 and payload["status"] == "FAIL"


# --------------------------------------------------------------------------- #
# inicon
# --------------------------------------------------------------------------- #
def _inicon(path: Path, rows: list[tuple[int, int]]) -> Path:
    path.write_text("".join(f"{t} {b}\n" for t, b in rows), encoding="utf-8")
    return path


def test_check_inicon(tmp_path: Path) -> None:
    good = _inicon(tmp_path / "INICON", [(2, 5), (40, 5), (17, 5)])
    assert check_inicon(good, nsample=3, max_start=40, bands={5})["status"] == "PASS"

    cases = {
        "rows": ([(2, 5), (3, 5)], {}),
        "distinct starts": ([(2, 5), (2, 5), (3, 5)], {}),
        "start range": ([(1, 5), (3, 5), (4, 5)], {}),
        "start bands": ([(2, 5), (3, 6), (4, 5)], {}),
    }
    for name, (rows, _) in cases.items():
        r = check_inicon(_inicon(tmp_path / f"I_{len(name)}", rows), nsample=3, max_start=40, bands={5})
        assert r["status"] == "FAIL" and _statuses(r)[name] == "FAIL", name
    too_late = check_inicon(_inicon(tmp_path / "late", [(2, 5), (3, 5), (41, 5)]), nsample=3, max_start=40)
    assert _statuses(too_late)["start range"] == "FAIL" and "start bands" not in _statuses(too_late)


def test_check_inicon_refuses_bad_file(tmp_path: Path) -> None:
    with pytest.raises(SafetyError, match="missing"):
        check_inicon(tmp_path / "nope", nsample=1, max_start=3)
    (tmp_path / "bad").write_text("2\n", encoding="utf-8")
    with pytest.raises(SafetyError, match="start step"):
        check_inicon(tmp_path / "bad", nsample=1, max_start=3)


def test_check_inicon_campaign_defaults_and_cli(campaign_dir: Path) -> None:
    # conftest campaign: inicon nsample 1, tmax 3, bands 5..5; DISH with namd.nsw 2 caps the start at 2
    d = inicon_defaults(load_campaign(campaign_dir / "namd_campaign.yaml"))
    assert d == {"nsample": 1, "max_start": 2, "bands": {5}}
    (campaign_dir / "namd").mkdir()
    _inicon(campaign_dir / "namd" / "INICON", [(2, 5)])
    code, payload, _ = run_cli(["check", "inicon"], cwd=campaign_dir)
    assert code == 0 and payload["status"] == "PASS"
    code, payload, _ = run_cli(["check", "inicon", "--bands", "6"], cwd=campaign_dir)
    assert code == 3 and payload["status"] == "FAIL"


# --------------------------------------------------------------------------- #
# accepted
# --------------------------------------------------------------------------- #
def _report(path: Path, status: str) -> str:
    path.write_text(json.dumps({"status": status, "checks": []}), encoding="utf-8")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_check_accepted(tmp_path: Path) -> None:
    _report(tmp_path / "p.json", "PASS")
    assert check_accepted("nac", tmp_path / "p.json", None)["status"] == "PASS"
    digest = _report(tmp_path / "w.json", "WARN")
    tsv = tmp_path / "ACCEPTED_CHECKS.tsv"
    tsv.write_text(f"check\treport_sha256\treason\nedges\t{digest}\tPI accepted the edges WARN\n", encoding="utf-8")
    assert check_accepted("nac", tmp_path / "w.json", tsv)["status"] == "FAIL"  # listed for edges, not nac
    r = check_accepted("edges", tmp_path / "w.json", tsv)
    assert r["status"] == "ACCEPTED" and r["reason"] == "PI accepted the edges WARN"
    _report(tmp_path / "w.json", "FAIL")  # a different report: its sha256 is not the accepted one
    assert check_accepted("edges", tmp_path / "w.json", tsv)["status"] == "FAIL"
    assert check_accepted("edges", tmp_path / "w.json", None)["status"] == "FAIL"


def test_check_accepted_refusals(tmp_path: Path) -> None:
    with pytest.raises(SafetyError, match="no report"):
        check_accepted("nac", tmp_path / "missing.json", None)
    _report(tmp_path / "w.json", "WARN")
    (tmp_path / "bad.tsv").write_text("nac\tnot-a-hash\tx\n", encoding="utf-8")
    with pytest.raises(SafetyError, match="expected"):
        check_accepted("nac", tmp_path / "w.json", tmp_path / "bad.tsv")


def test_check_accepted_cli_exit_codes(tmp_path: Path) -> None:
    digest = _report(tmp_path / "w.json", "WARN")
    (tmp_path / "acc.tsv").write_text(f"nac\t{digest}\tok\n", encoding="utf-8")
    code, payload, _ = run_cli(["check", "accepted", "nac", "w.json", "--accepted", "acc.tsv"], cwd=tmp_path)
    assert code == 0 and payload["status"] == "ACCEPTED"
    code, payload, _ = run_cli(["check", "accepted", "edges", "w.json", "--accepted", "acc.tsv"], cwd=tmp_path)
    assert code == 3 and payload["status"] == "FAIL"
