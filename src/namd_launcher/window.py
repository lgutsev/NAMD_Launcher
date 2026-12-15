"""``inamd window``: cut a NAMD window out of a long AIMD XDATCAR, with sha256 provenance.

Standard library only, read-only on the source. This is the one implementation
of the ``slice_window.py`` helper that desk packages used to carry (PD031,
PD045, PD057): the bytes it writes are the same, so a ``window_sha256``
recorded from that script is reproduced here.

- ``inamd window slice SOURCE [OUT] --first F --last L [--sha256 HEX]`` writes
  the source's 7-line header and configurations F..L (1-based, as counted in
  the source) renumbered 1..(L-F+1). Without ``OUT`` nothing is written and only
  the slice's sha256 is reported (the "read pins" use).
- ``inamd window info SOURCE`` reports the header (species, counts), the frame
  count and the source sha256.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from collections.abc import Iterator
from pathlib import Path
from typing import Any, TextIO

from .cli import register
from .errors import SafetyError

_BLOCK = 1 << 22


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(_BLOCK), b""):
            digest.update(block)
    return digest.hexdigest()


def _header(handle: TextIO, source: str | Path) -> tuple[list[str], int]:
    header = [handle.readline() for _ in range(7)]
    counts = header[6].split()
    if not counts or not all(tok.isdigit() for tok in counts):
        raise ValueError(f"{source}: line 7 is not the atom counts (VASP 5 XDATCAR expected)")
    return header, sum(int(tok) for tok in counts)


def _frames(handle: TextIO, n_atoms: int, source: str | Path) -> Iterator[tuple[int, list[str]]]:
    """Yield (1-based frame number, coordinate rows) for every complete configuration."""

    k = 0
    while True:
        line = handle.readline()
        if not line:
            return
        if "configuration" not in line:
            continue
        k += 1
        rows = [handle.readline() for _ in range(n_atoms)]
        if len(rows) < n_atoms or not rows[-1].strip():
            raise ValueError(f"{source}: frame {k} is incomplete")
        yield k, rows


def _slice_lines(source: str | Path, first: int, last: int) -> Iterator[str]:
    """Yield the text of the slice, line by line, exactly as it is written."""

    with open(source, encoding="utf-8", errors="strict") as handle:
        header, n_atoms = _header(handle, source)
        yield from header
        written = 0
        for k, rows in _frames(handle, n_atoms, source):
            if k < first:
                continue
            written += 1
            yield f"Direct configuration= {written:7d}\n"
            yield from rows
            if k == last:
                break
    if written != last - first + 1:
        raise ValueError(f"{source} has only {written} frames from {first}; wanted {first}..{last}")


def slice_window(
    source: str | Path,
    out: str | Path | None,
    *,
    first: int,
    last: int,
    expected_sha256: str | None = None,
) -> dict[str, Any]:
    """Cut frames ``first..last`` of ``source``; write them to ``out`` unless it is None.

    Refuses to overwrite ``out``; writes ``out.part`` first and renames it only
    once every frame was found and complete.
    """

    if first < 1 or last < first:
        raise ValueError("need 1 <= first <= last")
    if out is not None and os.path.exists(out):
        raise SafetyError(f"{out} exists; never overwritten")
    src_sha = sha256_file(source)
    if expected_sha256 and src_sha != expected_sha256.lower():
        raise SafetyError(f"{source} sha256 {src_sha}, expected {expected_sha256}")

    digest = hashlib.sha256()
    n_atoms = 0
    if out is None:
        for line in _slice_lines(source, first, last):
            digest.update(line.encode("utf-8"))
    else:
        tmp = f"{out}.part"
        try:
            with open(tmp, "w", encoding="utf-8", newline="\n") as handle:
                for line in _slice_lines(source, first, last):
                    handle.write(line)
                    digest.update(line.encode("utf-8"))
        except BaseException:
            if os.path.exists(tmp):
                os.remove(tmp)
            raise
        os.replace(tmp, out)
    with open(source, encoding="utf-8") as handle:
        _, n_atoms = _header(handle, source)
    return {
        "source": str(source),
        "source_sha256": src_sha,
        "first": first,
        "last": last,
        "frames": last - first + 1,
        "atoms": n_atoms,
        "out": None if out is None else str(out),
        "out_sha256": digest.hexdigest(),
    }


def xdatcar_info(source: str | Path) -> dict[str, Any]:
    with open(source, encoding="utf-8") as handle:
        header, n_atoms = _header(handle, source)
        frames = sum(1 for _ in _frames(handle, n_atoms, source))
    return {
        "source": str(source),
        "sha256": sha256_file(source),
        "species": header[5].split(),
        "counts": [int(tok) for tok in header[6].split()],
        "atoms": n_atoms,
        "frames": frames,
    }


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _cmd_slice(args: argparse.Namespace) -> int:
    result = slice_window(args.source, args.out, first=args.first, last=args.last, expected_sha256=args.sha256)
    print(json.dumps(result))
    return 0


def _cmd_info(args: argparse.Namespace) -> int:
    print(json.dumps(xdatcar_info(args.source)))
    return 0


@register
def _register(commands: Any, add_campaign_option: Any) -> None:
    parser = commands.add_parser("window", help="Cut a NAMD window out of an XDATCAR (sha256 provenance)")
    sub = parser.add_subparsers(dest="window_command", required=True)

    cut = sub.add_parser("slice", help="Write frames FIRST..LAST of SOURCE to OUT (or only hash them)")
    cut.add_argument("source")
    cut.add_argument("out", nargs="?", help="omit to write nothing and report only the slice sha256")
    cut.add_argument("--first", type=int, required=True)
    cut.add_argument("--last", type=int, required=True)
    cut.add_argument("--sha256", help="expected sha256 of SOURCE; refuse on mismatch")
    cut.set_defaults(func=_cmd_slice)

    info = sub.add_parser("info", help="Species, counts, frame count and sha256 of an XDATCAR")
    info.add_argument("source")
    info.set_defaults(func=_cmd_info)
