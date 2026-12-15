"""``inamd hfnamd`` and ``inamd env``: record the binaries and environment a package runs with.

The one implementation of the ``setup_hfnamd.sh`` helper and of the
verification half of ``setup_env.sh`` that desk packages used to carry
(PD031, PD045, PD057). Everything is written under ``<home>/tools/``:

- ``inamd hfnamd record BINARY --modules "..." --launch "..."`` records an
  hfnamd already built on the cluster: ``tools/HFNAMD_OK`` (binary path,
  sha256, mode, modules, launch, UTC time) and ``tools/hfnamd_env.sh`` (the
  module line, then ``HFNAMD_LAUNCH=...``). Never overwrites ``HFNAMD_OK``.
- ``inamd hfnamd build --src DIR --modules "..." --launch "..."`` copies a
  Hefei-NAMD source tree (by default this checkout's
  ``third_party/_src/Hefei-NAMD-DEV``) to ``tools/build/``, compiles it there
  with ``make -f linux/Makefile tdm`` after the module line, copies the binary
  to ``tools/bin/hfnamd`` and records it as above (mode ``build``).
- ``inamd env record`` writes ``tools/ENV_OK``: Python and library versions,
  the NAMD_Launcher commit, each fetched engine's commit, and a CA-NAC /
  vaspwfc import check. A previous ``ENV_OK`` is kept as ``ENV_OK.<UTC>``.

Installing NAMD_Launcher itself (conda environment, clone at the pin,
``pip install -e``) necessarily happens before ``inamd`` exists; see
docs/desk-packages.md for the short bootstrap a package keeps.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import importlib
import json
import os
import shlex
import shutil
import subprocess
import sys
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

from . import __version__
from .cli import register
from .errors import DependencyError, SafetyError
from .window import sha256_file

ENGINES = ("CA-NAC", "VaspBandUnfolding", "Hefei-NAMD-DEV", "Hefei-NAMD")
ENV_MODULES = ("numpy", "scipy", "ase", "yaml")
REPO_ROOT = Path(__file__).resolve().parents[2]


def utc_now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _tools(home: str | Path) -> Path:
    return Path(home).resolve() / "tools"


# --------------------------------------------------------------------------- #
# hfnamd
# --------------------------------------------------------------------------- #
def record_hfnamd(home: str | Path, binary: str | Path, *, modules: str, launch: str, mode: str = "existing") -> dict:
    """Write ``tools/HFNAMD_OK`` and ``tools/hfnamd_env.sh`` for ``binary``."""

    tools = _tools(home)
    ok = tools / "HFNAMD_OK"
    if ok.exists():
        raise SafetyError(f"{ok} exists; never overwritten")
    if not modules.strip() or not launch.strip():
        raise ValueError("--modules and --launch must not be empty")
    path = Path(binary).resolve()
    if not path.is_file() or not os.access(path, os.X_OK):
        raise SafetyError(f"{path} is not an executable")
    when = utc_now()
    tools.mkdir(parents=True, exist_ok=True)
    env_text = f"# written by inamd hfnamd {__version__} {when}\n{modules}\nHFNAMD_LAUNCH={shlex.quote(launch)}\n"
    (tools / "hfnamd_env.sh").write_bytes(env_text.encode("utf-8"))
    record = {
        "binary": path.as_posix(),
        "sha256": sha256_file(path),
        "mode": mode,
        "modules": modules,
        "launch": launch,
        "checked": when,
    }
    ok.write_bytes("".join(f"{key} {value}\n" for key, value in record.items()).encode("utf-8"))
    return {**record, "hfnamd_ok": str(ok), "hfnamd_env": str(tools / "hfnamd_env.sh")}


def _make(src: Path, modules: str, log: Path) -> int:
    script = 'set -e; eval "$1"; cd "$2"; make -f linux/Makefile tdm'
    with open(log, "w", encoding="utf-8") as handle:
        return subprocess.run(
            ["bash", "-c", script, "inamd-hfnamd-build", modules, str(src)],
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=False,
        ).returncode


def build_hfnamd(
    home: str | Path,
    src: str | Path,
    *,
    modules: str,
    launch: str,
    runner: Callable[[Path, str, Path], int] = _make,
) -> dict:
    """Compile a copy of ``src`` under ``tools/build`` and record ``tools/bin/hfnamd``."""

    tools = _tools(home)
    if (tools / "HFNAMD_OK").exists():
        raise SafetyError(f"{tools / 'HFNAMD_OK'} exists; never overwritten")
    src = Path(src)
    if not src.is_dir():
        raise SafetyError(f"{src} missing: fetch the engines first (third_party/fetch.sh)")
    build = tools / "build" / src.name
    if build.exists():
        raise SafetyError(f"{build} exists: review it")
    (tools / "bin").mkdir(parents=True, exist_ok=True)
    shutil.copytree(src, build)
    log = tools / "build" / "hfnamd_build.log"
    if runner(build, modules, log) != 0 or not (build / "hfnamd").is_file():
        raise SafetyError(f"build failed; see {log}")
    target = tools / "bin" / "hfnamd"
    shutil.copy2(build / "hfnamd", target)
    return record_hfnamd(home, target, modules=modules, launch=launch, mode="build")


# --------------------------------------------------------------------------- #
# env
# --------------------------------------------------------------------------- #
def _git_head(path: Path) -> str:
    proc = subprocess.run(["git", "-C", str(path), "rev-parse", "HEAD"], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise DependencyError(f"{path}: not a git checkout ({proc.stderr.strip()})")
    return proc.stdout.strip()


def _versions(modules: Sequence[str]) -> list[str]:
    parts = ["python", sys.version.split()[0]]
    for name in modules:
        try:
            module = importlib.import_module(name)
        except ImportError as exc:
            raise DependencyError(f"{name} does not import: {exc}") from None
        parts += ["pyyaml" if name == "yaml" else name, str(getattr(module, "__version__", "?"))]
    return [" ".join(parts)]


def _engines_import(src: Path) -> None:
    code = "import CAnac, vaspwfc"
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(src / "CA-NAC"), str(src / "VaspBandUnfolding")])
    proc = subprocess.run([sys.executable, "-s", "-c", code], env=env, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise DependencyError(f"CA-NAC or vaspwfc does not import: {proc.stderr.strip()[-400:]}")


def record_env(
    home: str | Path,
    *,
    repo: str | Path = REPO_ROOT,
    engines: Sequence[str] = ENGINES,
    modules: Sequence[str] = ENV_MODULES,
    check_imports: bool = True,
) -> dict:
    """Write ``tools/ENV_OK``; keep an existing one as ``ENV_OK.<UTC>``."""

    repo = Path(repo)
    src = repo / "third_party" / "_src"
    lines = _versions(modules)
    lines.append(f"inamd {__version__}")
    head = _git_head(repo)
    lines.append(f"namd_launcher {head}")
    commits = {}
    for name in engines:
        if not (src / name).is_dir():
            raise DependencyError(f"{src / name} missing: run third_party/fetch.sh")
        commits[name] = _git_head(src / name)
        lines.append(f"{name} {commits[name]}")
    if check_imports:
        _engines_import(src)
    lines.append(f"env {sys.prefix}")
    when = utc_now()
    lines.append(f"checked {when}")

    tools = _tools(home)
    tools.mkdir(parents=True, exist_ok=True)
    ok = tools / "ENV_OK"
    kept = None
    if ok.is_file() and ok.stat().st_size:
        kept = tools / f"ENV_OK.{when.replace('-', '').replace(':', '')}"
        if not kept.exists():
            shutil.copy2(ok, kept)
    ok.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    return {"env_ok": str(ok), "kept": None if kept is None else str(kept), "namd_launcher": head, "engines": commits}


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _cmd_record(args: argparse.Namespace) -> int:
    print(json.dumps(record_hfnamd(args.home, args.binary, modules=args.modules, launch=args.launch)))
    return 0


def _cmd_build(args: argparse.Namespace) -> int:
    src = args.src or REPO_ROOT / "third_party" / "_src" / "Hefei-NAMD-DEV"
    print(json.dumps(build_hfnamd(args.home, src, modules=args.modules, launch=args.launch)))
    return 0


def _cmd_env(args: argparse.Namespace) -> int:
    repo = Path(args.repo) if args.repo else REPO_ROOT
    print(json.dumps(record_env(args.home, repo=repo, check_imports=not args.no_import_check)))
    return 0


@register
def _register(commands: Any, add_campaign_option: Any) -> None:
    hf = commands.add_parser("hfnamd", help="Record (or build and record) the hfnamd binary a package runs")
    sub = hf.add_subparsers(dest="hfnamd_command", required=True)
    for name, helptext in (
        ("record", "Record an hfnamd already built on this cluster"),
        ("build", "Compile Hefei-NAMD under tools/build and record tools/bin/hfnamd"),
    ):
        p = sub.add_parser(name, help=helptext)
        if name == "record":
            p.add_argument("binary")
            p.set_defaults(func=_cmd_record)
        else:
            p.add_argument("--src", help="Hefei-NAMD source tree (default: this checkout's Hefei-NAMD-DEV)")
            p.set_defaults(func=_cmd_build)
        p.add_argument("--modules", required=True, help='run-time module line, e.g. "module load intel-mpi"')
        p.add_argument("--launch", required=True, help='launch prefix, e.g. "mpirun -np 128"')
        p.add_argument("--home", default=".", help="package home; files go to <home>/tools (default .)")

    env = commands.add_parser("env", help="Record the Python environment and engine commits")
    esub = env.add_subparsers(dest="env_command", required=True)
    rec = esub.add_parser("record", help="Write <home>/tools/ENV_OK")
    rec.add_argument("--home", default=".")
    rec.add_argument("--repo", help="NAMD_Launcher checkout (default: the one inamd runs from, editable install)")
    rec.add_argument("--no-import-check", action="store_true", help="skip the CA-NAC / vaspwfc import check")
    rec.set_defaults(func=_cmd_env)
