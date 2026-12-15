"""``inamd scf summary``: per-frame summary of the NAC single points. Read-only; standard library.

The one implementation of the ``scf_summary.py`` helper that desk packages
used to carry (PD031, PD045, PD057); with default options its JSON has the same
keys and values.

For each folder ``NNN`` in [first, last] (zero-padded to ``--digits``):

- state: ``converged`` when OUTCAR has "aborting loop because EDIFF is reached"
  and "General timing"; ``unconverged`` (timing but no EDIFF line),
  ``incomplete`` or ``no OUTCAR`` otherwise. Elapsed time, maximum memory,
  NELECT, E-fermi and NBANDS from OUTCAR; electronic steps from the DAV:/RMM:
  lines of OSZICAR;
- band edges from EIGENVAL (gamma, ISPIN 1): energy and occupation of bands
  vbm-1 .. vbm+2; gap = e(vbm+1) - e(vbm);
- where bands vbm and vbm+1 sit, from PROCAR (LORBIT 11): the fraction of each
  band's projection on each element of ``--elements`` (default Pb, I, Cl), the
  organic atoms (C, H, N, O, F) and the rest, with species from POSCAR;
- WAVECAR size in bytes.

A folder without a converged OUTCAR is reported as such and never fails the
summary. Refuses to overwrite ``--out``.
"""

from __future__ import annotations

import argparse
import json
import os
import re
from pathlib import Path
from typing import Any

from .cli import register
from .errors import SafetyError

ORGANIC = frozenset({"C", "H", "N", "O", "F"})
DEFAULT_ELEMENTS = ("Pb", "I", "Cl")

_OUTCAR_FIELDS = (
    ("seconds", r"Elapsed time \(sec\):\s+([\d.]+)", float),
    ("max_memory_kb", r"Maximum memory used \(kb\):\s+([\d.]+)", float),
    ("nelect", r"NELECT\s*=\s*([\d.]+)", float),
    ("e_fermi", r"E-fermi\s*:\s*(-?[\d.]+)", float),
    ("nbands", r"NBANDS\s*=\s*(\d+)", int),
)


def _read(path: str | Path) -> str:
    with open(path, encoding="utf-8", errors="replace") as handle:
        return handle.read()


def poscar_species(poscar: str | Path) -> list[str]:
    """One element symbol per atom, from a VASP-5 POSCAR."""

    lines = _read(poscar).splitlines()
    names, counts = lines[5].split(), [int(tok) for tok in lines[6].split()]
    return [name for name, count in zip(names, counts, strict=True) for _ in range(count)]


def read_eigenval(path: str | Path, bands: list[int]) -> tuple[int, int, int, dict[int, Any]]:
    """NELECT, NKPTS, NBANDS and ``{band: (energy, occupation or None)}`` of the first k-point."""

    lines = _read(path).splitlines()
    nelect, nkpts, nbands = (int(float(tok)) for tok in lines[5].split()[:3])
    rows: dict[int, tuple[float, float | None]] = {}
    for line in lines[8 : 8 + nbands]:
        parts = line.split()
        rows[int(parts[0])] = (float(parts[1]), float(parts[2]) if len(parts) > 2 else None)
    return nelect, nkpts, nbands, {band: rows.get(band) for band in bands}


def _group(element: str, elements: tuple[str, ...]) -> str:
    if element in elements:
        return element
    return "organic" if element in ORGANIC else "other"


def procar_fractions(
    path: str | Path, bands: list[int], species: list[str], elements: tuple[str, ...] = DEFAULT_ELEMENTS
) -> dict[int, dict[str, float]]:
    """Fraction of each band's ``tot`` projection on each element group (first k-point, first spin)."""

    groups = {i: _group(element, elements) for i, element in enumerate(species)}
    out: dict[int, dict[str, float]] = {}
    want = set(bands)
    current: int | None = None
    reading = False
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            match = re.match(r"\s*band\s+(\d+)\s+#", line)
            if match:
                band = int(match.group(1))
                current = band if band in want else None
                reading = False
                if current is not None:
                    out[current] = {}
                continue
            if current is None:
                continue
            tokens = line.split()
            if not tokens:
                continue
            if tokens[0] == "ion":
                reading = True
                continue
            if reading and tokens[0] == "tot":
                total = sum(out[current].values()) or 1.0
                out[current] = {g: round(v / total, 4) for g, v in sorted(out[current].items())}
                current, reading = None, False
                if len(out) == len(want) and all(isinstance(v, dict) and v for v in out.values()):
                    break
                continue
            if reading and tokens[0].isdigit():
                group = groups.get(int(tokens[0]) - 1, "other")
                out[current][group] = out[current].get(group, 0.0) + float(tokens[-1])
    return out


def summarize_frame(folder: str | Path, vbm: int, elements: tuple[str, ...] = DEFAULT_ELEMENTS) -> dict[str, Any]:
    folder = str(folder)
    result: dict[str, Any] = {"folder": os.path.basename(folder)}
    outcar = os.path.join(folder, "OUTCAR")
    if not os.path.isfile(outcar):
        result["state"] = "no OUTCAR"
        return result
    text = _read(outcar)
    done = "aborting loop because EDIFF is reached" in text and "General timing" in text
    result["state"] = "converged" if done else ("unconverged" if "General timing" in text else "incomplete")
    for key, pattern, cast in _OUTCAR_FIELDS:
        found = re.findall(pattern, text)
        if found:
            result[key] = cast(found[-1])
    oszicar = os.path.join(folder, "OSZICAR")
    if os.path.isfile(oszicar):
        result["electronic_steps"] = sum(1 for line in _read(oszicar).splitlines() if line.startswith(("DAV:", "RMM:")))
    eigenval = os.path.join(folder, "EIGENVAL")
    if os.path.isfile(eigenval) and done:
        bands = [vbm - 1, vbm, vbm + 1, vbm + 2]
        _, nkpts, _, rows = read_eigenval(eigenval, bands)
        result["eigenval"] = {str(b): rows[b] for b in bands}
        if rows.get(vbm) and rows.get(vbm + 1):
            result["gap_eV"] = round(rows[vbm + 1][0] - rows[vbm][0], 5)
        result["eigenval_nkpts"] = nkpts
    procar = os.path.join(folder, "PROCAR")
    if os.path.isfile(procar) and done:
        species = poscar_species(os.path.join(folder, "POSCAR"))
        fractions = procar_fractions(procar, [vbm, vbm + 1], species, elements)
        result["band_character"] = {str(k): v for k, v in fractions.items()}
    wavecar = os.path.join(folder, "WAVECAR")
    if os.path.isfile(wavecar):
        result["wavecar_bytes"] = os.path.getsize(wavecar)
    return result


def _stats(values: list[float], ndigits: int) -> dict[str, float] | None:
    if not values:
        return None
    return {"min": min(values), "max": max(values), "mean": round(sum(values) / len(values), ndigits)}


def _edges_occupied(frame: dict[str, Any], vbm: int) -> bool:
    eig = frame.get("eigenval") or {}
    low, high = eig.get(str(vbm)), eig.get(str(vbm + 1))
    # An EIGENVAL without occupations (old VASP) counts as unknown, not as a crash.
    return bool(low and low[1] is not None and low[1] > 0.99 and high and high[1] is not None and high[1] < 0.01)


def scf_summary(
    snapshots: str | Path,
    *,
    first: int,
    last: int,
    vbm: int,
    digits: int = 3,
    elements: tuple[str, ...] = DEFAULT_ELEMENTS,
) -> dict[str, Any]:
    """``{"summary": ..., "frames": [...]}`` for folders ``first..last`` under ``snapshots``."""

    if first < 1 or last < first:
        raise ValueError("need 1 <= first <= last")
    frames = [
        summarize_frame(os.path.join(str(snapshots), f"{k:0{digits}d}"), vbm, elements) for k in range(first, last + 1)
    ]
    conv = [f for f in frames if f["state"] == "converged"]
    summary = {
        "first": first,
        "last": last,
        "vbm_band": vbm,
        "frames": len(frames),
        "converged": len(conv),
        "not_converged": [f["folder"] for f in frames if f["state"] != "converged"],
        "nelect": sorted({f.get("nelect") for f in conv}),
        "vbm_occupied_cbm_empty": sum(1 for f in conv if _edges_occupied(f, vbm)),
        "gap_eV": _stats([f["gap_eV"] for f in conv if "gap_eV" in f], 5),
        "seconds": _stats([f["seconds"] for f in conv if "seconds" in f], 1),
        "max_memory_kb": max((f.get("max_memory_kb", 0) for f in conv), default=None),
        "electronic_steps_max": max((f.get("electronic_steps", 0) for f in conv), default=None),
        "wavecar_bytes_total": sum(f.get("wavecar_bytes", 0) for f in frames),
    }
    return {"summary": summary, "frames": frames}


def write_summary(result: dict[str, Any], out: str | Path) -> None:
    if os.path.exists(out):
        raise SafetyError(f"{out} exists; never overwritten")
    tmp = f"{out}.part"
    with open(tmp, "w", encoding="utf-8") as handle:
        json.dump(result, handle, indent=1)
        handle.write("\n")
    os.replace(tmp, out)


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _cmd_summary(args: argparse.Namespace) -> int:
    if os.path.exists(args.out):
        raise SafetyError(f"{args.out} exists; never overwritten")
    elements = tuple(tok for tok in args.elements.split(",") if tok)
    result = scf_summary(
        args.snapshots, first=args.first, last=args.last, vbm=args.vbm, digits=args.digits, elements=elements
    )
    write_summary(result, args.out)
    print(json.dumps(result["summary"]))
    return 0


def _cmd_pending(args: argparse.Namespace) -> int:
    from .scfframes import pending_frames

    result = pending_frames(
        args.snapshots, first=args.first, last=args.last, digits=args.digits, move_partial=args.move_partial
    )
    if args.list:
        for path in result["pending_paths"]:
            print(path)
    else:
        print(json.dumps(result))
    return 0


def _cmd_hardlink(args: argparse.Namespace) -> int:
    from .scfframes import hardlink_inputs

    print(json.dumps(hardlink_inputs(args.snapshots, digits=args.digits)))
    return 0


@register
def _register(commands: Any, add_campaign_option: Any) -> None:
    parser = commands.add_parser("scf", help="Summaries of the snapshot single points")
    sub = parser.add_subparsers(dest="scf_command", required=True)
    summ = sub.add_parser("summary", help="Convergence, band edges and band character per frame")
    summ.add_argument("snapshots", help="folder holding NNN/ single-point folders")
    summ.add_argument("--first", type=int, required=True)
    summ.add_argument("--last", type=int, required=True)
    summ.add_argument("--vbm", type=int, required=True, help="1-based VBM band index")
    summ.add_argument("--out", required=True, help="JSON written here; never overwritten")
    summ.add_argument("--digits", type=int, default=3, help="zero padding of the frame folders (default 3)")
    summ.add_argument(
        "--elements",
        default=",".join(DEFAULT_ELEMENTS),
        help="comma-separated elements reported on their own in band_character (default Pb,I,Cl)",
    )
    summ.set_defaults(func=_cmd_summary)

    pend = sub.add_parser("pending", help="Frames still to run in [first, last] (resumable single points)")
    pend.add_argument("snapshots")
    pend.add_argument("--first", type=int, required=True)
    pend.add_argument("--last", type=int, required=True)
    pend.add_argument("--digits", type=int, default=3)
    pend.add_argument("--move-partial", action="store_true", help="move interrupted outputs to <frame>/partial_<UTC>/")
    pend.add_argument("--list", action="store_true", help="print one pending folder path per line instead of JSON")
    pend.set_defaults(func=_cmd_pending)

    link = sub.add_parser("hardlink", help="Hard-link snapshots/{INCAR,KPOINTS,POTCAR} into every frame folder")
    link.add_argument("snapshots")
    link.add_argument("--digits", type=int, default=3)
    link.set_defaults(func=_cmd_hardlink)
