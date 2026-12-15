"""inamd scf pending / hardlink: resumable snapshot single points."""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from namd_launcher.errors import SafetyError
from namd_launcher.scfframes import frame_state, hardlink_inputs, pending_frames

from ._helpers import run_cli

DONE = " General timing\n aborting loop because EDIFF is reached\n"


def _snapshots(root: Path, n: int, *, symlinks: bool = False) -> Path:
    root.mkdir(parents=True)
    for name in ("INCAR", "KPOINTS", "POTCAR"):
        (root / name).write_text(f"{name} shared\n", encoding="utf-8")
    for k in range(1, n + 1):
        d = root / f"{k:03d}"
        d.mkdir()
        (d / "POSCAR").write_text(f"frame {k}\n", encoding="utf-8")
        for name in ("INCAR", "KPOINTS", "POTCAR"):
            if symlinks:
                try:
                    os.symlink(os.path.join("..", name), d / name)
                except OSError:
                    pytest.skip("symlinks not permitted here")
            else:
                (d / name).write_text(f"{name} shared\n", encoding="utf-8")
    return root


def _finish(folder: Path, outcar: str = DONE, wavecar: bool = True) -> None:
    (folder / "OUTCAR").write_text(outcar, encoding="utf-8")
    if wavecar:
        (folder / "WAVECAR").write_bytes(b"\1" * 16)


def test_frame_states(tmp_path: Path) -> None:
    snap = _snapshots(tmp_path / "s", 5)
    _finish(snap / "001")
    _finish(snap / "002", outcar=" General timing\n")  # NELM
    _finish(snap / "003", outcar=" running\n", wavecar=False)  # interrupted
    _finish(snap / "004", wavecar=False)  # converged, no WAVECAR
    states = [frame_state(snap / f"{k:03d}") for k in range(1, 6)]
    assert states == ["done", "unconverged", "interrupted", "no_wavecar", "fresh"]


def test_pending_skips_done_and_moves_partial(tmp_path: Path) -> None:
    snap = _snapshots(tmp_path / "s", 4)
    _finish(snap / "001")
    _finish(snap / "003", outcar=" running\n")
    with pytest.raises(SafetyError, match="--move-partial"):
        pending_frames(snap, first=1, last=4)
    assert (snap / "003" / "OUTCAR").exists()  # nothing moved on refusal
    r = pending_frames(snap, first=1, last=4, move_partial=True)
    assert r["done"] == 1 and r["pending"] == ["002", "003", "004"]
    partial = snap / "003" / r["moved_partial"]["003"]
    assert sorted(p.name for p in partial.iterdir()) == ["OUTCAR", "WAVECAR"]
    assert not (snap / "003" / "OUTCAR").exists() and (snap / "003" / "POSCAR").exists()
    assert pending_frames(snap, first=2, last=2)["pending"] == ["002"]


def test_pending_refuses_nelm_missing_wavecar_and_bad_inputs(tmp_path: Path) -> None:
    snap = _snapshots(tmp_path / "s", 3)
    _finish(snap / "002", outcar=" General timing\n")
    with pytest.raises(SafetyError, match="EDIFF"):
        pending_frames(snap, first=1, last=3, move_partial=True)
    assert pending_frames(snap, first=3, last=3)["pending"] == ["003"]
    _finish(snap / "001", wavecar=False)
    with pytest.raises(SafetyError, match="without a WAVECAR"):
        pending_frames(snap, first=1, last=1)
    (snap / "003" / "KPOINTS").unlink()
    with pytest.raises(SafetyError, match="KPOINTS"):
        pending_frames(snap, first=3, last=3)
    with pytest.raises(SafetyError, match="missing"):
        pending_frames(snap, first=3, last=9)


def test_hardlink_replaces_symlinks(tmp_path: Path) -> None:
    snap = _snapshots(tmp_path / "s", 3, symlinks=True)
    with pytest.raises(SafetyError, match="symlink"):
        pending_frames(snap, first=1, last=3)
    r = hardlink_inputs(snap)
    assert r["folders"] == 3 and r["linked_now"] == 9
    for k in (1, 2, 3):
        for name in ("INCAR", "KPOINTS", "POTCAR"):
            target = snap / f"{k:03d}" / name
            assert not target.is_symlink() and os.path.samefile(target, snap / name)
    assert hardlink_inputs(snap)["linked_now"] == 0  # idempotent
    assert pending_frames(snap, first=1, last=3)["pending"] == ["001", "002", "003"]


def test_hardlink_replaces_identical_copies(tmp_path: Path) -> None:
    snap = _snapshots(tmp_path / "s", 2)
    r = hardlink_inputs(snap)
    assert r["linked_now"] == 6 and r["folders"] == 2
    assert os.path.samefile(snap / "002" / "POTCAR", snap / "POTCAR")
    assert not any(p.name.startswith(".") for p in (snap / "001").iterdir())


def test_hardlink_refuses_different_content(tmp_path: Path) -> None:
    snap = _snapshots(tmp_path / "s", 2)
    (snap / "002" / "INCAR").write_text("ENCUT = 999\n", encoding="utf-8")
    with pytest.raises(SafetyError, match="never overwritten"):
        hardlink_inputs(snap)
    assert (snap / "002" / "INCAR").read_text(encoding="utf-8") == "ENCUT = 999\n"
    assert not os.path.samefile(snap / "001" / "INCAR", snap / "INCAR")  # nothing changed on refusal


def test_pending_cli_list(tmp_path: Path) -> None:
    snap = _snapshots(tmp_path / "s", 3)
    _finish(snap / "002")
    import subprocess
    import sys

    proc = subprocess.run(
        [sys.executable, "-m", "namd_launcher", "scf", "pending", str(snap), "--first", "1", "--last", "3", "--list"],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0
    assert [Path(p).name for p in proc.stdout.split()] == ["001", "003"]
    code, payload, _ = run_cli(["scf", "hardlink", str(snap)], cwd=tmp_path)
    assert code == 0 and payload["folders"] == 3
