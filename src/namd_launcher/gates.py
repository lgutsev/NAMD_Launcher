"""Gates a calculation package runs between stages: ``inamd check scf``, ``check inicon``, ``check accepted``.

Ported from the PD045/PD057 job script (P20 NAMD windows), where they were
inline bash/Python:

- ``check scf``: a chunk of snapshot single points is usable for CA-NAC only
  if every frame converged, NELECT is the expected value in every frame, and
  the VBM band is occupied and the CBM band empty in every frame.
- ``check inicon``: before hfnamd, the INICON file has the expected number of
  rows, distinct start steps inside [2, last allowed step], and start bands
  inside the allowed set.
- ``check accepted``: a stage that follows a value check runs only if the
  check's report says PASS, or the report's exact sha256 is listed for that
  check in an accepted-checks TSV (``check<TAB>report_sha256<TAB>reason``), so
  accepting a WARN is a recorded, reviewable decision.

Each returns a report with ``status`` PASS/FAIL (``accepted`` may also say
ACCEPTED); the CLI exits 0 on PASS/ACCEPTED and 3 otherwise.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

from .errors import SafetyError
from .scfsummary import scf_summary, write_summary
from .window import sha256_file


def _item(name: str, ok: bool, detail: str) -> dict[str, str]:
    return {"check": name, "status": "PASS" if ok else "FAIL", "detail": detail}


def _status(items: list[dict[str, str]]) -> str:
    return "PASS" if all(i["status"] == "PASS" for i in items) else "FAIL"


# --------------------------------------------------------------------------- #
# scf
# --------------------------------------------------------------------------- #
def check_scf(
    snapshots: str | Path,
    *,
    first: int,
    last: int,
    vbm: int,
    nelect: float,
    digits: int = 3,
    summary_out: str | Path | None = None,
) -> dict[str, Any]:
    """PASS when every frame in [first, last] converged with NELECT and filled VBM / empty CBM."""

    result = scf_summary(snapshots, first=first, last=last, vbm=vbm, digits=digits)
    if summary_out is not None:
        write_summary(result, summary_out)
    s = result["summary"]
    n = s["frames"]
    items = [
        _item("converged", s["converged"] == n, f"{s['converged']} of {n}; not converged: {s['not_converged'][:20]}"),
        _item("NELECT", s["nelect"] == [float(nelect)], f"{s['nelect']} (expected {float(nelect)})"),
        _item(
            "VBM occupied, CBM empty",
            s["vbm_occupied_cbm_empty"] == n,
            f"bands {vbm}/{vbm + 1} in {s['vbm_occupied_cbm_empty']} of {n} frames",
        ),
    ]
    return {
        "check": "scf",
        "status": _status(items),
        "snapshots": str(snapshots),
        "first": first,
        "last": last,
        "checks": items,
        "summary": s,
        "summary_json": None if summary_out is None else str(summary_out),
    }


# --------------------------------------------------------------------------- #
# inicon
# --------------------------------------------------------------------------- #
def check_inicon(
    path: str | Path,
    *,
    nsample: int,
    max_start: int,
    bands: set[int] | None = None,
    min_start: int = 2,
) -> dict[str, Any]:
    """PASS when INICON has ``nsample`` rows, distinct starts in [min_start, max_start], bands in ``bands``."""

    path = Path(path)
    if not path.is_file():
        raise SafetyError(f"{path} is missing: run `inamd inicon` (and `hefei prepare`) first")
    rows = [line.split() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    try:
        starts = [int(r[0]) for r in rows]
        start_bands = [int(r[1]) for r in rows]
    except (IndexError, ValueError):
        raise SafetyError(f"{path}: every row must be '<start step> <band>'") from None
    items = [
        _item("rows", len(rows) == nsample, f"{len(rows)} (expected {nsample})"),
        _item("distinct starts", len(set(starts)) == len(starts), f"{len(set(starts))} distinct of {len(starts)}"),
        _item(
            "start range",
            bool(starts) and min(starts) >= min_start and max(starts) <= max_start,
            f"[{min(starts, default=None)}, {max(starts, default=None)}] within [{min_start}, {max_start}]",
        ),
    ]
    if bands is not None:
        found = sorted(set(start_bands))
        items.append(_item("start bands", set(found) <= bands, f"{found} within {sorted(bands)}"))
    return {
        "check": "inicon",
        "status": _status(items),
        "inicon": str(path),
        "sha256": sha256_file(path),
        "checks": items,
    }


def inicon_defaults(campaign: Any) -> dict[str, Any]:
    """nsample, the last allowed start step and the allowed bands, as ``inamd inicon`` draws them."""

    cfg, namd = campaign.inicon, campaign.namd
    hi = int(cfg["tmax"])
    if namd["algo"] == "DISH" and namd.get("nsw") is not None:
        hi = min(hi, int(namd["nsw"]))
    return {
        "nsample": int(cfg["nsample"]),
        "max_start": hi,
        "bands": set(range(int(cfg["band_min"]), int(cfg["band_max"]) + 1)),
    }


# --------------------------------------------------------------------------- #
# accepted
# --------------------------------------------------------------------------- #
def read_accepted(tsv: str | Path) -> list[dict[str, str]]:
    """Rows of an accepted-checks TSV (header ``check  report_sha256  reason``)."""

    out = []
    lines = Path(tsv).read_text(encoding="utf-8").splitlines()
    for number, line in enumerate(lines, 1):
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        if number == 1 and parts[:2] == ["check", "report_sha256"]:
            continue
        if len(parts) < 2 or len(parts[1]) != 64:
            raise SafetyError(f"{tsv}:{number}: expected 'check<TAB>sha256<TAB>reason'")
        out.append({"check": parts[0], "report_sha256": parts[1].lower(), "reason": "\t".join(parts[2:])})
    return out


def check_accepted(name: str, report: str | Path, accepted: str | Path | None) -> dict[str, Any]:
    """PASS when ``report`` says PASS; ACCEPTED when its sha256 is listed for ``name``; FAIL otherwise."""

    report = Path(report)
    if not report.is_file() or not report.stat().st_size:
        raise SafetyError(f"no report {report}: run `inamd check {name}` first")
    status = json.loads(report.read_text(encoding="utf-8")).get("status")
    digest = sha256_file(report)
    out: dict[str, Any] = {"check": "accepted", "name": name, "report": str(report), "report_status": status,
                           "report_sha256": digest}
    if status == "PASS":
        return {**out, "status": "PASS"}
    if accepted is not None and os.path.isfile(accepted):
        for row in read_accepted(accepted):
            if row["check"] == name and row["report_sha256"] == digest:
                return {**out, "status": "ACCEPTED", "reason": row["reason"], "accepted": str(accepted)}
    return {**out, "status": "FAIL", "reason": f"check {name} is {status} and its sha256 is not accepted"}
