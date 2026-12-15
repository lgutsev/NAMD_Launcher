"""inamd window / scf / render / hfnamd / env: the helpers desk packages used to copy."""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
from pathlib import Path

import pytest

from namd_launcher.errors import ConfigurationError, DependencyError, SafetyError
from namd_launcher.render import fill_template, render_campaign, render_window
from namd_launcher.scfsummary import scf_summary
from namd_launcher.toolchain import build_hfnamd, record_env, record_hfnamd
from namd_launcher.window import slice_window, xdatcar_info

from ._desk_fixtures import TEMPLATE, window_entry, write_scf_frames, write_window_table, write_xdatcar
from ._helpers import run_cli


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# --------------------------------------------------------------------------- #
# window
# --------------------------------------------------------------------------- #
def test_slice_writes_header_and_renumbered_frames(tmp_path: Path) -> None:
    src = write_xdatcar(tmp_path / "XDATCAR", 20)
    out = tmp_path / "win"
    r = slice_window(src, out, first=5, last=7)
    lines = out.read_text(encoding="utf-8").splitlines()
    source = src.read_text(encoding="utf-8").splitlines()
    assert lines[:7] == source[:7]
    assert [ln for ln in lines if "configuration" in ln] == [
        "Direct configuration=       1",
        "Direct configuration=       2",
        "Direct configuration=       3",
    ]
    # frame 5 of the source is frame 1 of the slice
    k = source.index("Direct configuration=     5")
    assert lines[8:11] == source[k + 1 : k + 4]
    assert len(lines) == 7 + 3 * 4
    assert r["frames"] == 3 and r["atoms"] == 3
    assert r["out_sha256"] == _sha(out) and r["source_sha256"] == _sha(src)
    assert b"\r\n" not in out.read_bytes()


def test_slice_without_out_reports_the_same_sha(tmp_path: Path) -> None:
    src = write_xdatcar(tmp_path / "XDATCAR", 12)
    written = slice_window(src, tmp_path / "w", first=2, last=11)
    hashed = slice_window(src, None, first=2, last=11)
    assert hashed["out"] is None and hashed["out_sha256"] == written["out_sha256"]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["XDATCAR", "w"]


def test_slice_refusals(tmp_path: Path) -> None:
    src = write_xdatcar(tmp_path / "XDATCAR", 5)
    (tmp_path / "exists").write_text("keep", encoding="utf-8")
    with pytest.raises(SafetyError, match="never overwritten"):
        slice_window(src, tmp_path / "exists", first=1, last=2)
    assert (tmp_path / "exists").read_text(encoding="utf-8") == "keep"
    with pytest.raises(SafetyError, match="expected"):
        slice_window(src, tmp_path / "w", first=1, last=2, expected_sha256="0" * 64)
    with pytest.raises(ValueError, match="only 2 frames from 4"):
        slice_window(src, tmp_path / "w", first=4, last=9)
    with pytest.raises(ValueError, match="1 <= first <= last"):
        slice_window(src, tmp_path / "w", first=3, last=2)
    assert not (tmp_path / "w").exists() and not (tmp_path / "w.part").exists()
    assert slice_window(src, tmp_path / "w", first=1, last=5, expected_sha256=_sha(src).upper())["frames"] == 5


def test_slice_refuses_incomplete_frame_and_vasp4(tmp_path: Path) -> None:
    src = write_xdatcar(tmp_path / "XDATCAR", 3)
    text = src.read_text(encoding="utf-8").splitlines()
    (tmp_path / "cut").write_text("\n".join(text[:-1]) + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="frame 3 is incomplete"):
        slice_window(tmp_path / "cut", tmp_path / "w", first=1, last=3)
    text[6] = "Pb I"
    (tmp_path / "v4").write_text("\n".join(text) + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="line 7"):
        slice_window(tmp_path / "v4", tmp_path / "w", first=1, last=1)


def test_window_info(tmp_path: Path) -> None:
    src = write_xdatcar(tmp_path / "XDATCAR", 9)
    info = xdatcar_info(src)
    assert info["species"] == ["Pb", "I"] and info["counts"] == [1, 2]
    assert info["frames"] == 9 and info["atoms"] == 3 and info["sha256"] == _sha(src)


# --------------------------------------------------------------------------- #
# scf summary
# --------------------------------------------------------------------------- #
def test_scf_summary(tmp_path: Path) -> None:
    snap = write_scf_frames(tmp_path / "snapshots", vbm=4)
    r = scf_summary(snap, first=1, last=4, vbm=4)
    s, frames = r["summary"], {f["folder"]: f for f in r["frames"]}
    assert s["frames"] == 4 and s["converged"] == 2
    assert s["not_converged"] == ["003", "004"]
    assert frames["003"]["state"] == "incomplete" and frames["004"]["state"] == "no OUTCAR"
    assert s["gap_eV"] == {"min": 1.5, "max": 1.7, "mean": 1.6}
    assert s["vbm_occupied_cbm_empty"] == 2 and s["nelect"] == [8.0]
    assert s["seconds"] == {"min": 100.5, "max": 201.0, "mean": 150.8}
    assert s["electronic_steps_max"] == 3 and s["max_memory_kb"] == 4000.0
    assert s["wavecar_bytes_total"] == 1024 * (1 + 2 + 3)
    char = frames["001"]["band_character"]
    assert set(char) == {"4", "5"}
    for fractions in char.values():
        assert set(fractions) == {"Pb", "I", "organic"}
        assert sum(fractions.values()) == pytest.approx(1.0, abs=1e-3)
    assert "eigenval" not in frames["003"]  # only read for converged frames


def test_scf_summary_elements_option(tmp_path: Path) -> None:
    snap = write_scf_frames(tmp_path / "snapshots", vbm=4)
    r = scf_summary(snap, first=1, last=1, vbm=4, elements=("Pb",))
    assert set(r["frames"][0]["band_character"]["4"]) == {"Pb", "organic", "other"}


def test_scf_cli_refuses_overwrite(tmp_path: Path) -> None:
    snap = write_scf_frames(tmp_path / "snapshots", vbm=4)
    args = ["scf", "summary", str(snap), "--first", "1", "--last", "2", "--vbm", "4", "--out", "s.json"]
    code, payload, _ = run_cli(args, cwd=tmp_path)
    assert code == 0 and payload["converged"] == 2
    assert json.loads((tmp_path / "s.json").read_text(encoding="utf-8"))["summary"] == payload
    code, _, err = run_cli(args, cwd=tmp_path)
    assert code == 2 and "never overwritten" in err


# --------------------------------------------------------------------------- #
# render
# --------------------------------------------------------------------------- #
def test_render_three_and_four_band(tmp_path: Path) -> None:
    text = render_window(TEMPLATE, window_entry())
    assert "# window sys_w1 (sys w1), 250.001-250.500 ps" in text
    assert "nac: {bmin: 729, bmax: 731, bmin_stored: 679, bmax_stored: 780}" in text
    assert "inicon: {seed: 20261215, band_min: 730, band_max: 731}" in text
    four = render_window(TEMPLATE, window_entry(), four_band=True)
    assert "namd: {bmin: 728, bmax: 731}" in four and "seed: 20261215" in four


@pytest.mark.parametrize(
    "override",
    [{"cbm": 731}, {"bmax": 732}, {"nelect": 1456}, {"bmin_stored": 729}, {"bmax_stored": 731}, {"bmin": 728}],
)
def test_render_refuses_band_layout(override: dict) -> None:
    with pytest.raises(ConfigurationError, match="VBM, CBM, CBM\\+1"):
        render_window(TEMPLATE, window_entry(**override))


def test_render_refuses_unfilled_and_missing_keys() -> None:
    with pytest.raises(ConfigurationError, match="@NSW@"):
        fill_template("nsw: @NSW@ seed: @SEED@", {"SEED": 1})
    entry = window_entry()
    del entry["inicon_seed"]
    with pytest.raises(ConfigurationError, match="inicon_seed"):
        render_window(TEMPLATE, entry)


def test_render_campaign_file_and_cli(tmp_path: Path) -> None:
    cfg = write_window_table(tmp_path / "cfg.json", window_entry(), window_entry(id="sys_w2", inicon_seed=5))
    (tmp_path / "t.yaml").write_text(TEMPLATE, encoding="utf-8")
    r = render_campaign(cfg, tmp_path / "t.yaml", "sys_w2", tmp_path / "a.yaml")
    assert r["window"] == "sys_w2" and r["seed"] == 5 and r["bands"] == [729, 731] and r["stored"] == [679, 780]
    assert r["sha256"] == _sha(tmp_path / "a.yaml")
    assert b"\r\n" not in (tmp_path / "a.yaml").read_bytes()
    with pytest.raises(SafetyError):
        render_campaign(cfg, tmp_path / "t.yaml", "sys_w2", tmp_path / "a.yaml")
    with pytest.raises(ConfigurationError, match="no window"):
        render_campaign(cfg, tmp_path / "t.yaml", "nope", tmp_path / "b.yaml")

    code, payload, _ = run_cli(
        ["render", "campaign", "sys_w1", "b.yaml", "--config", "cfg.json", "--template", "t.yaml", "--four-band"],
        cwd=tmp_path,
    )
    assert code == 0 and payload["bands"] == [728, 731]
    proc = subprocess.run(
        [*_inamd(), "render", "get", "sys_w1", "times_ps", "--config", "cfg.json"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0 and json.loads(proc.stdout) == [250.001, 250.5]


def _inamd() -> list[str]:
    import sys

    return [sys.executable, "-m", "namd_launcher"]


# --------------------------------------------------------------------------- #
# hfnamd
# --------------------------------------------------------------------------- #
def _fake_binary(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"#!/bin/sh\necho hfnamd\n")
    path.chmod(0o755)
    return path


def _read_ok(path: Path) -> dict[str, str]:
    return dict(line.split(" ", 1) for line in path.read_text(encoding="utf-8").splitlines())


def test_hfnamd_record(tmp_path: Path) -> None:
    binary = _fake_binary(tmp_path / "cluster" / "hfnamd")
    home = tmp_path / "pkg"
    r = record_hfnamd(home, binary, modules="module purge; module load intel-mpi", launch="mpirun -np 128")
    ok = _read_ok(home / "tools" / "HFNAMD_OK")
    assert list(ok) == ["binary", "sha256", "mode", "modules", "launch", "checked"]
    assert ok["sha256"] == _sha(binary) == r["sha256"] and ok["mode"] == "existing"
    assert ok["modules"] == "module purge; module load intel-mpi" and ok["launch"] == "mpirun -np 128"
    env = (home / "tools" / "hfnamd_env.sh").read_text(encoding="utf-8").splitlines()
    assert env[1] == "module purge; module load intel-mpi" and env[2] == "HFNAMD_LAUNCH='mpirun -np 128'"
    with pytest.raises(SafetyError, match="never overwritten"):
        record_hfnamd(home, binary, modules="m", launch="l")


def test_hfnamd_record_refuses_missing_binary(tmp_path: Path) -> None:
    with pytest.raises(SafetyError, match="not an executable"):
        record_hfnamd(tmp_path, tmp_path / "nope", modules="m", launch="l")
    assert not (tmp_path / "tools" / "HFNAMD_OK").exists()


def test_hfnamd_build_with_fake_make(tmp_path: Path) -> None:
    src = tmp_path / "Hefei-NAMD-DEV"
    (src / "linux").mkdir(parents=True)
    (src / "linux" / "Makefile").write_text("tdm:\n", encoding="utf-8")
    calls = []

    def fake_make(build: Path, modules: str, log: Path) -> int:
        calls.append((build, modules))
        _fake_binary(build / "hfnamd")
        log.write_text("built\n", encoding="utf-8")
        return 0

    home = tmp_path / "pkg"
    r = build_hfnamd(home, src, modules="module load mkl", launch="srun", runner=fake_make)
    assert calls == [(home.resolve() / "tools" / "build" / "Hefei-NAMD-DEV", "module load mkl")]
    assert r["mode"] == "build" and r["binary"].endswith("tools/bin/hfnamd")
    assert not (src / "hfnamd").exists()  # the source tree is never built in place
    with pytest.raises(SafetyError, match="never overwritten"):
        build_hfnamd(home, src, modules="m", launch="l", runner=fake_make)


def test_hfnamd_build_failure_records_nothing(tmp_path: Path) -> None:
    src = tmp_path / "Hefei-NAMD-DEV"
    src.mkdir()
    home = tmp_path / "pkg"
    with pytest.raises(SafetyError, match="build failed"):
        build_hfnamd(home, src, modules="m", launch="l", runner=lambda b, m, log: 2)
    assert not (home / "tools" / "HFNAMD_OK").exists()
    with pytest.raises(SafetyError, match="review it"):
        build_hfnamd(home, src, modules="m", launch="l", runner=lambda b, m, log: 0)


# --------------------------------------------------------------------------- #
# env
# --------------------------------------------------------------------------- #
def _git_repo(path: Path) -> str:
    path.mkdir(parents=True)
    (path / "f").write_text(path.name, encoding="utf-8")
    for args in (
        ["init", "-q"],
        ["add", "f"],
        ["-c", "user.name=t", "-c", "user.email=t@example.invalid", "commit", "-q", "-m", "x"],
    ):
        subprocess.run(["git", "-C", str(path), *args], check=True, capture_output=True)
    return subprocess.run(["git", "-C", str(path), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()


@pytest.mark.skipif(shutil.which("git") is None, reason="needs git")
def test_env_record(tmp_path: Path) -> None:
    repo = tmp_path / "NAMD_Launcher"
    head = _git_repo(repo)
    engine = _git_repo(repo / "third_party" / "_src" / "CA-NAC")
    home = tmp_path / "pkg"
    r = record_env(home, repo=repo, engines=("CA-NAC",), modules=("json",), check_imports=False)
    lines = (home / "tools" / "ENV_OK").read_text(encoding="utf-8").splitlines()
    assert lines[0].startswith("python ") and " json " in lines[0]
    assert f"namd_launcher {head}" in lines and f"CA-NAC {engine}" in lines
    assert lines[-1].startswith("checked ") and r["kept"] is None

    (home / "tools" / "ENV_OK").write_text("old\n", encoding="utf-8")
    r = record_env(home, repo=repo, engines=("CA-NAC",), modules=("json",), check_imports=False)
    assert Path(r["kept"]).read_text(encoding="utf-8") == "old\n"


@pytest.mark.skipif(shutil.which("git") is None, reason="needs git")
def test_env_record_refuses_missing_engine_and_module(tmp_path: Path) -> None:
    repo = tmp_path / "NAMD_Launcher"
    _git_repo(repo)
    with pytest.raises(DependencyError, match="fetch.sh"):
        record_env(tmp_path, repo=repo, engines=("CA-NAC",), modules=(), check_imports=False)
    with pytest.raises(DependencyError, match="does not import"):
        record_env(tmp_path, repo=repo, engines=(), modules=("no_such_module_xyz",), check_imports=False)
    assert not (tmp_path / "tools" / "ENV_OK").exists()
