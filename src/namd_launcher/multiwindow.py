"""Multi-window campaigns: ``inamd tasks map`` and ``inamd pool``.

A package that runs several NAMD windows (independent time windows of one
AIMD run, each its own campaign) as one Slurm array needs two small pieces of
bookkeeping, ported from PD045/PD057:

- **Task map.** Array task ``t`` maps to (window ``k``, step ``s``). The first
  ``block * windows`` tasks are ``t = block * k + s`` (``s < block``); tasks
  added later in a version 2 follow as ``t = block * windows + windows * e + k``
  for extra step ``s = block + e`` (PD045: block 10, 15 windows, two extra
  steps: tasks 150-164 are step 10, 165-179 step 11).
- **Pooling τ.** Windows that are independent nuclear samples of *one* system
  may be pooled: mean τ, the between-window standard deviation and standard
  error (SD / sqrt(n)). Windows of different systems or configurations must not
  be pooled; that is the caller's choice of inputs. Each window's
  ``namd/shprop_fit.json`` is read as written by ``inamd shprop``.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

from .cli import _json, register
from .errors import ConfigurationError, SafetyError
from .window import sha256_file


# --------------------------------------------------------------------------- #
# task map
# --------------------------------------------------------------------------- #
def task_to_window_step(task: int, *, windows: int, block: int = 10, extra: int = 0) -> tuple[int, int]:
    if windows < 1 or block < 1 or extra < 0:
        raise ConfigurationError("need windows >= 1, block >= 1, extra >= 0")
    if task < 0:
        raise ConfigurationError("task must be >= 0")
    if task < block * windows:
        return task // block, task % block
    j = task - block * windows
    if j < extra * windows:
        return j % windows, block + j // windows
    raise ConfigurationError(f"task {task}: the map has tasks 0-{(block + extra) * windows - 1}")


def window_step_to_task(window: int, step: int, *, windows: int, block: int = 10, extra: int = 0) -> int:
    if not 0 <= window < windows:
        raise ConfigurationError(f"window index {window} outside 0-{windows - 1}")
    if 0 <= step < block:
        return block * window + step
    if block <= step < block + extra:
        return block * windows + windows * (step - block) + window
    raise ConfigurationError(f"step {step} outside 0-{block + extra - 1}")


# --------------------------------------------------------------------------- #
# pooling
# --------------------------------------------------------------------------- #
def pool_tau(fits: list[str | Path], *, min_r2: float = 0.9) -> dict[str, Any]:
    """Mean, SD and SE of τ over the given ``shprop_fit.json`` files (one per window)."""

    if len(fits) < 2:
        raise SafetyError("pooling needs at least two windows")
    rows = []
    for path in fits:
        path = Path(path)
        if path.is_dir():
            path = path / "namd" / "shprop_fit.json"
        if not path.is_file():
            raise SafetyError(f"{path} is missing: run `inamd shprop` in that window")
        data = json.loads(path.read_text(encoding="utf-8"))
        for key in ("tau", "tau_unit", "r_squared"):
            if key not in data:
                raise SafetyError(f"{path}: no {key!r}")
        rows.append(
            {
                "fit": str(path),
                "sha256": sha256_file(path),
                "tau": float(data["tau"]),
                "tau_unit": data["tau_unit"],
                "r_squared": float(data["r_squared"]),
                "skipped_incomplete": len(data.get("skipped_incomplete") or []),
            }
        )
    units = {r["tau_unit"] for r in rows}
    if len(units) != 1:
        raise SafetyError(f"windows use different time units {sorted(units)}: refit in one unit first")
    taus = [r["tau"] for r in rows]
    n = len(taus)
    mean = sum(taus) / n
    sd = math.sqrt(sum((t - mean) ** 2 for t in taus) / (n - 1))
    notes = []
    low = [r["fit"] for r in rows if r["r_squared"] < min_r2]
    if low:
        notes.append(f"{len(low)} windows with R^2 < {min_r2}")
    partial = [r["fit"] for r in rows if r["skipped_incomplete"]]
    if partial:
        notes.append(f"{len(partial)} windows left out incomplete SHPROP files")
    return {
        "windows": n,
        "tau_unit": units.pop(),
        "tau_mean": round(mean, 6),
        "tau_sd": round(sd, 6),
        "tau_se": round(sd / math.sqrt(n), 6),
        "tau_min": min(taus),
        "tau_max": max(taus),
        "status": "WARN" if notes else "PASS",
        "notes": notes,
        "per_window": rows,
    }


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _cmd_map(args: argparse.Namespace) -> int:
    kw = {"windows": args.windows, "block": args.block, "extra": args.extra}
    if args.task is not None:
        window, step = task_to_window_step(args.task, **kw)
        _json({"task": args.task, "window": window, "step": step})
    elif args.window is not None and args.step is not None:
        _json({"task": window_step_to_task(args.window, args.step, **kw), "window": args.window, "step": args.step})
    else:
        raise ValueError("give --task, or --window and --step")
    return 0


def _cmd_pool(args: argparse.Namespace) -> int:
    out = pool_tau(args.fits, min_r2=args.min_r2)
    if args.out:
        if Path(args.out).exists():
            raise SafetyError(f"{args.out} exists; never overwritten")
        Path(args.out).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    _json(out)
    return 0


@register
def _register(commands: Any, add_campaign_option: Any) -> None:
    tasks = commands.add_parser("tasks", help="Array task <-> (window, step) map of a multi-window package")
    sub = tasks.add_subparsers(dest="tasks_command", required=True)
    m = sub.add_parser("map", help="task -> window, step (or back with --window/--step)")
    m.add_argument("--windows", type=int, required=True)
    m.add_argument("--block", type=int, default=10, help="steps per window in the first block (default 10)")
    m.add_argument("--extra", type=int, default=0, help="steps added after the first block (default 0)")
    m.add_argument("--task", type=int)
    m.add_argument("--window", type=int)
    m.add_argument("--step", type=int)
    m.set_defaults(func=_cmd_map)

    pool = commands.add_parser("pool", help="Pool tau over windows of one system: mean, SD, SE")
    pool.add_argument("fits", nargs="+", help="shprop_fit.json files, or window campaign folders")
    pool.add_argument("--min-r2", type=float, default=0.9, help="WARN below this R^2 (default 0.9)")
    pool.add_argument("--out", help="write the result here (never overwritten)")
    pool.set_defaults(func=_cmd_pool)
