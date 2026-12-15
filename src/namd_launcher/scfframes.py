"""Resumable snapshot single points: ``inamd scf pending`` and ``inamd scf hardlink``.

Ported from the PD045/PD057 job script (``scf_range``), which ran one VASP
single point per frame folder and could be resubmitted after a time limit:

- a frame is *done* when its OUTCAR has "aborting loop because EDIFF is
  reached" and "General timing" and its WAVECAR is non-empty;
- a frame whose OUTCAR has "General timing" but not the EDIFF line finished
  without converging (NELM reached), and a converged frame without a WAVECAR,
  are refused, never rerun silently;
- any other frame with outputs was interrupted: with ``move_partial`` its
  outputs move to ``<frame>/partial_<UTC>/`` (nothing is deleted or
  overwritten) and it is pending;
- a pending frame must hold INCAR, KPOINTS, POTCAR and POSCAR as regular,
  non-empty files (Singularity/Apptainer containers do not follow symlinks
  out of a folder; ``inamd scf hardlink`` replaces the launcher's symlinks
  with hard links).

The VASP launch itself stays in the package's job script (modules, srun).
"""

from __future__ import annotations

import datetime as _dt
import hashlib
import os
from pathlib import Path
from typing import Any

from .errors import SafetyError

OUTPUTS = (
    "OUTCAR", "OSZICAR", "WAVECAR", "EIGENVAL", "PROCAR", "vasprun.xml", "CONTCAR", "DOSCAR", "XDATCAR",
    "IBZKPT", "PCDAT", "REPORT", "vasp.out",
)  # fmt: skip
INPUTS = ("INCAR", "KPOINTS", "POTCAR", "POSCAR")
SHARED_INPUTS = ("INCAR", "KPOINTS", "POTCAR")
EDIFF_LINE = "aborting loop because EDIFF is reached"
TIMING_LINE = "General timing"


def _utc() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def frame_state(folder: str | Path) -> str:
    """``done``, ``unconverged`` (NELM), ``no_wavecar``, ``interrupted`` (outputs, no timing) or ``fresh``."""

    folder = Path(folder)
    outcar = folder / "OUTCAR"
    if outcar.is_file() and outcar.stat().st_size:
        text = outcar.read_text(encoding="utf-8", errors="replace")
        timed = TIMING_LINE in text
        if timed and EDIFF_LINE in text:
            wavecar = folder / "WAVECAR"
            if wavecar.is_file() and wavecar.stat().st_size:
                return "done"
            return "no_wavecar"  # converged, but nothing for CA-NAC to read: review, as the desk script did
        if timed:
            return "unconverged"
        return "interrupted"
    if outcar.exists() or any((folder / name).exists() for name in OUTPUTS):
        return "interrupted"
    return "fresh"


def _inputs_ok(folder: Path) -> list[str]:
    bad = []
    for name in INPUTS:
        path = folder / name
        if path.is_symlink() or not path.is_file() or not path.stat().st_size:
            bad.append(name)
    return bad


def pending_frames(
    snapshots: str | Path, *, first: int, last: int, digits: int = 3, move_partial: bool = False
) -> dict[str, Any]:
    """Classify frames ``first..last``; optionally move interrupted outputs aside.

    Raises ``SafetyError`` for a missing folder, an unconverged (NELM) frame, an
    interrupted frame when ``move_partial`` is False, or a pending frame whose
    inputs are missing or symlinks.
    """

    if first < 1 or last < first:
        raise ValueError("need 1 <= first <= last")
    root = Path(snapshots)
    folders = [root / f"{k:0{digits}d}" for k in range(first, last + 1)]
    missing = [str(f) for f in folders if not f.is_dir()]
    if missing:
        raise SafetyError(f"frame folders missing: {missing[:5]}")
    states = {f.name: frame_state(f) for f in folders}
    unconverged = [name for name, s in states.items() if s == "unconverged"]
    if unconverged:
        raise SafetyError(f"finished without reaching EDIFF (NELM?): {unconverged}; review before rerunning")
    no_wavecar = [name for name, s in states.items() if s == "no_wavecar"]
    if no_wavecar:
        raise SafetyError(f"converged without a WAVECAR: {no_wavecar}; review before rerunning")
    interrupted = [name for name, s in states.items() if s == "interrupted"]
    if interrupted and not move_partial:
        raise SafetyError(
            f"interrupted frames {interrupted[:10]}: rerun with --move-partial to move their outputs aside"
        )
    pending = [f for f in folders if states[f.name] != "done"]
    bad = {f.name: _inputs_ok(f) for f in pending}
    bad = {k: v for k, v in bad.items() if v}
    if bad:
        first_bad = next(iter(bad.items()))
        raise SafetyError(
            f"{len(bad)} pending frames lack regular inputs, e.g. {first_bad[0]}: {first_bad[1]} "
            "(missing, empty or a symlink: run `inamd scf hardlink`)"
        )
    moved: dict[str, str] = {}
    stamp = _utc()
    for name in interrupted:
        target = root / name / f"partial_{stamp}"
        target.mkdir()
        for out in OUTPUTS:
            if (root / name / out).exists() or (root / name / out).is_symlink():
                os.replace(root / name / out, target / out)
        moved[name] = target.name
    return {
        "snapshots": str(root),
        "first": first,
        "last": last,
        "done": sum(1 for s in states.values() if s == "done"),
        "pending": [f.name for f in pending],
        "pending_paths": [str(f) for f in pending],
        "moved_partial": moved,
    }


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def hardlink_inputs(snapshots: str | Path, *, digits: int = 3, names: tuple[str, ...] = SHARED_INPUTS) -> dict:
    """Make every ``NNN/{INCAR,KPOINTS,POTCAR}`` a hard link to ``snapshots/<name>``.

    A symlink, or a file already identical in content, is replaced; a regular
    file with different content is refused (never overwritten).
    """

    root = Path(snapshots)
    shared = {}
    for name in names:
        src = root / name
        if src.is_symlink() or not src.is_file():
            raise SafetyError(f"{src} must be a regular file")
        shared[name] = (src, _sha(src))
    folders = sorted(p for p in root.iterdir() if p.is_dir() and p.name.isdigit() and len(p.name) == digits)
    if not folders:
        raise SafetyError(f"no {digits}-digit frame folders in {root}")
    conflicts = []
    for folder in folders:
        for name, (src, digest) in shared.items():
            target = folder / name
            if target.exists() and not target.is_symlink() and not os.path.samefile(src, target):
                if _sha(target) != digest:
                    conflicts.append(str(target))
    if conflicts:
        raise SafetyError(
            f"{len(conflicts)} inputs differ from the shared ones, e.g. {conflicts[0]}; never overwritten"
        )
    linked = 0
    for folder in folders:
        for name, (src, _) in shared.items():
            target = folder / name
            if target.exists() and not target.is_symlink() and os.path.samefile(src, target):
                continue
            tmp = folder / f".{name}.link"
            if tmp.exists():
                tmp.unlink()
            os.link(src, tmp)
            os.replace(tmp, target)
            linked += 1
    return {
        "snapshots": str(root),
        "folders": len(folders),
        "linked_now": linked,
        "inputs": {name: digest for name, (_, digest) in shared.items()},
    }
