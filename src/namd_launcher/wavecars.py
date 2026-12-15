"""``inamd wavecars remove``: delete snapshot WAVECARs once CA-NAC no longer needs them.

Ported from PD045 step 9. WAVECARs are the largest files of a campaign
(hundreds of GB for a 500-frame window) and are needed only until CA-NAC has
stored its time overlaps. They are removed only when

- ``check nac`` is PASS, or its report's sha256 is accepted in the
  accepted-checks TSV (``inamd check accepted``), and
- every frame 1..NSW-1 holds the CA-NAC caches ``nac_ps.npy``, ``eig_ps.npy``
  and ``tdolap_<bs>_<bx>_<ikpt>_<ispin>_ps.npy`` (so a later
  ``nac rewindow`` still works).

Each WAVECAR's folder, size and sha256 are appended to ``WAVECAR_REMOVAL.tsv``
(next to the campaign) and flushed to disk *before* it is removed; a symlink or
non-regular WAVECAR is refused. Without ``--execute`` nothing is removed: the
command reports what would be.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import os
from pathlib import Path
from typing import Any

from .cli import _json, register
from .config import Campaign, load_campaign
from .errors import SafetyError
from .gates import check_accepted
from .rewindow import cache_names
from .window import sha256_file

LOG = "WAVECAR_REMOVAL.tsv"
MARKER = "WAVECARS_REMOVED"


def _utc() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def remove_wavecars(campaign: Campaign, *, accepted: str | Path | None = None, execute: bool = False) -> dict:
    report = campaign.stage_dir("nac") / "check_nac.json"
    gate = check_accepted("nac", report, accepted)
    if gate["status"] not in ("PASS", "ACCEPTED"):
        raise SafetyError(f"check nac is {gate['report_status']} and not accepted: WAVECARs are kept")

    snap = campaign.stage_dir("snapshots")
    digits, nsw = int(campaign.snapshots["digits"]), int(campaign.snapshots["nsw"])
    folders = [snap / f"{k:0{digits}d}" for k in range(1, nsw + 1)]
    caches = cache_names(campaign.nac)
    lacking = [f.name for f in folders[:-1] if not all((f / c).is_file() and (f / c).stat().st_size for c in caches)]
    if lacking:
        raise SafetyError(
            f"{len(lacking)} frames lack the CA-NAC caches {caches}, e.g. {lacking[:5]}: WAVECARs are kept"
        )

    targets = []
    for folder in folders:
        wavecar = folder / "WAVECAR"
        if wavecar.is_symlink() or (wavecar.exists() and not wavecar.is_file()):
            raise SafetyError(f"{wavecar} is not a regular file")
        if wavecar.is_file():
            targets.append(wavecar)
    total = sum(p.stat().st_size for p in targets)
    out: dict[str, Any] = {
        "gate": {k: gate[k] for k in ("status", "report_sha256") if k in gate},
        "frames": len(folders),
        "wavecars": len(targets),
        "bytes": total,
        "mode": "execute" if execute else "dry-run",
    }
    if not execute:
        return {**out, "next": "re-run with --execute to log and remove them"}

    log = campaign.root / LOG
    new_log = not log.exists()
    removed = 0
    with open(log, "a", encoding="utf-8", newline="\n") as handle:
        if new_log:
            handle.write("folder\tbytes\tsha256\tremoved_utc\n")
        for wavecar in targets:
            handle.write(f"{wavecar.parent.name}\t{wavecar.stat().st_size}\t{sha256_file(wavecar)}\t{_utc()}\n")
            handle.flush()
            os.fsync(handle.fileno())
            wavecar.unlink()
            removed += 1
    logged = sum(1 for _ in log.open(encoding="utf-8")) - 1
    marker = campaign.root / MARKER
    lines = [f"removed_now {removed}", f"bytes_now {total}", f"logged {logged}", f"log_sha256 {sha256_file(log)}"]
    marker.write_text("\n".join([*lines, f"finished {_utc()}"]) + "\n", encoding="utf-8")
    return {**out, "removed_now": removed, "logged": logged, "log": str(log), "marker": str(marker)}


def _cmd(args: argparse.Namespace) -> int:
    _json(remove_wavecars(load_campaign(args.campaign), accepted=args.accepted, execute=args.execute))
    return 0


@register
def _register(commands: Any, add_campaign_option: Any) -> None:
    parser = commands.add_parser("wavecars", help="Remove snapshot WAVECARs once the CA-NAC caches are safe")
    sub = parser.add_subparsers(dest="wavecars_command", required=True)
    rm = sub.add_parser("remove", help="Gate on check nac + caches; log size and sha256; dry run unless --execute")
    add_campaign_option(rm)
    rm.add_argument("--accepted", help="accepted-checks TSV (check, report_sha256, reason)")
    rm.add_argument("--execute", action="store_true", help="actually remove (default: report only)")
    rm.set_defaults(func=_cmd)
