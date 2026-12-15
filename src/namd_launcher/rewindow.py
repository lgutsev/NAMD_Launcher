"""``inamd nac rewindow``: a new NAMD band window from another campaign's stored CA-NAC caches.

Ported from the PD045 step 10 (four-band sensitivity). CA-NAC stores the
time overlaps for ``[bmin_stored, bmax_stored]`` in every frame folder
(``tdolap_<bs>_<bx>_<ikpt>_<ispin>_ps.npy`` beside ``nac_ps.npy`` and
``eig_ps.npy``), so a different ``[bmin, bmax]`` inside that range needs only
CA-NAC's combine step: no WAVECAR is read.

Run it in the *new* campaign (its ``namd_campaign.yaml`` already carries the
new ``nac.bmin/bmax`` and the source's ``bmin_stored/bmax_stored`` and NSW):

1. ``inamd nac rewindow --from SOURCE_CAMPAIGN_DIR`` checks the stored range,
   that every frame 1..NSW-1 of the source has its caches, links the source's
   frame folders into ``snapshots/``, copies its ``snapshots_manifest.json``,
   renders ``input.py`` with ``skip_TDolap_calc = True`` and
   ``skip_NAC_calc = True``, and records one sha256 over the source's cache
   files in ``nac/rewindow.json``.
2. Run ``python input.py`` in ``snapshots/`` (the package's job).
3. ``inamd nac rewindow --verify`` recomputes that sha256 (the source caches
   must be unchanged) and checks that CA-NAC wrote ``CAnac_<bmin>_<bmax>_*``.
   Then ``nac collect`` and ``check nac`` as usual.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
from collections.abc import Callable
from pathlib import Path
from typing import Any

from .config import Campaign, load_campaign
from .errors import SafetyError
from .window import sha256_file

RECORD = "rewindow.json"
SKIP_FLAGS = ("skip_TDolap_calc", "skip_NAC_calc")


def cache_names(nac: dict[str, Any]) -> list[str]:
    bs, bx = nac["bmin_stored"], nac["bmax_stored"]
    return ["nac_ps.npy", "eig_ps.npy", f"tdolap_{bs}_{bx}_{nac['ikpt']}_{nac['ispin']}_ps.npy"]


def cache_hash(snapshots: Path) -> tuple[str, int]:
    """One sha256 over every ``*.npy`` under ``snapshots`` (relative path + content sha256), and the count."""

    files = sorted(p for p in snapshots.rglob("*.npy") if p.is_file())
    digest = hashlib.sha256()
    for path in files:
        digest.update(f"{sha256_file(path)}  {path.relative_to(snapshots).as_posix()}\n".encode())
    return digest.hexdigest(), len(files)


def combine_only(input_py: str) -> str:
    """Set both CA-NAC skip flags to True; refuse a template without exactly one line for each."""

    for flag in SKIP_FLAGS:
        input_py, n = re.subn(rf"(?m)^{flag}\s*=.*$", f"{flag} = True", input_py)
        if n != 1:
            raise SafetyError(f"input.py template has {n} '{flag} =' lines, expected 1")
    return input_py


def _frame_dirs(campaign: Campaign) -> list[Path]:
    digits = int(campaign.snapshots["digits"])
    nsw = int(campaign.snapshots["nsw"])
    return [campaign.stage_dir("snapshots") / f"{k:0{digits}d}" for k in range(1, nsw + 1)]


def _relative_symlink(source: Path, target: Path) -> None:
    os.symlink(os.path.relpath(source, target.parent), target, target_is_directory=True)


def rewindow(
    campaign: Campaign,
    source_root: str | Path,
    *,
    linker: Callable[[Path, Path], None] = _relative_symlink,
) -> dict[str, Any]:
    from .nac import prepare_nac

    source = load_campaign(Path(source_root) / "namd_campaign.yaml")
    new, old = campaign.nac, source.nac
    for key in ("bmin_stored", "bmax_stored", "ikpt", "ispin"):
        if new[key] != old[key]:
            raise SafetyError(f"nac.{key} is {new[key]} here but {old[key]} in the source: caches would not match")
    for key in ("nsw", "digits"):
        if campaign.snapshots[key] != source.snapshots[key]:
            raise SafetyError(f"snapshots.{key} differs from the source campaign")
    if not new["bmin_stored"] < new["bmin"] <= new["bmax"] < new["bmax_stored"]:
        raise SafetyError(
            f"new window {new['bmin']}-{new['bmax']} is not strictly inside the stored "
            f"{new['bmin_stored']}-{new['bmax_stored']}"
        )
    if (new["bmin"], new["bmax"]) == (old["bmin"], old["bmax"]):
        raise SafetyError("the new window equals the source's: nothing to rewindow")

    src_frames = _frame_dirs(source)
    caches = cache_names(old)
    lacking = [f.name for f in src_frames[:-1] if not all((f / c).is_file() and (f / c).stat().st_size for c in caches)]
    if lacking:
        raise SafetyError(f"{len(lacking)} source frames lack the CA-NAC caches {caches}, e.g. {lacking[:5]}")
    manifest = source.stage_dir("snapshots") / "snapshots_manifest.json"
    if not manifest.is_file():
        raise SafetyError(f"{manifest} is missing")

    snap = campaign.stage_dir("snapshots")
    if snap.exists() and any(snap.iterdir()):
        raise SafetyError(f"{snap} is not empty: review it (never overwritten)")
    record_path = campaign.stage_dir("nac") / RECORD
    if record_path.exists():
        raise SafetyError(f"{record_path} exists (never overwritten)")

    before, n_files = cache_hash(source.stage_dir("snapshots"))
    snap.mkdir(parents=True, exist_ok=True)
    shutil.copy2(manifest, snap / manifest.name)
    for src, dst in zip(src_frames, _frame_dirs(campaign), strict=True):
        linker(src.resolve(), dst)
    prepared = prepare_nac(campaign)
    input_py = snap / "input.py"
    input_py.write_text(combine_only(input_py.read_text(encoding="utf-8")), encoding="utf-8", newline="\n")

    record = {
        "source_campaign": str(source.path),
        "source_snapshots": str(source.stage_dir("snapshots")),
        "source_window": [old["bmin"], old["bmax"]],
        "window": [new["bmin"], new["bmax"]],
        "stored": [new["bmin_stored"], new["bmax_stored"]],
        "frames_with_caches": len(src_frames) - 1,
        "cache_files": n_files,
        "cache_hash_before": before,
        "input_py_sha256": sha256_file(input_py),
        "canac_found": prepared.get("canac", {}).get("found"),
        "next": "run `python input.py` in snapshots/, then `inamd nac rewindow --verify`",
    }
    record_path.parent.mkdir(parents=True, exist_ok=True)
    record_path.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    return {**record, "record": str(record_path)}


def verify_rewindow(campaign: Campaign) -> dict[str, Any]:
    record_path = campaign.stage_dir("nac") / RECORD
    if not record_path.is_file():
        raise SafetyError(f"{record_path} is missing: run `inamd nac rewindow --from ...` first")
    record = json.loads(record_path.read_text(encoding="utf-8"))
    after, n_files = cache_hash(Path(record["source_snapshots"]))
    bmin, bmax = record["window"]
    outputs = sorted(p.name for p in campaign.stage_dir("snapshots").glob(f"CAnac_{bmin}_{bmax}_*"))
    checks = [
        {"check": "source caches unchanged", "status": "PASS" if after == record["cache_hash_before"] else "FAIL",
         "detail": f"{record['cache_hash_before'][:16]} -> {after[:16]} ({n_files} files)"},
        {"check": f"CAnac_{bmin}_{bmax} written", "status": "PASS" if outputs else "FAIL",
         "detail": ", ".join(outputs[:4]) or "none"},
    ]  # fmt: skip
    status = "PASS" if all(c["status"] == "PASS" for c in checks) else "FAIL"
    return {"check": "rewindow", "status": status, "cache_hash_after": after, "checks": checks}
