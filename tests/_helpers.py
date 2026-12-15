"""Plain helper functions shared across test modules (not fixtures)."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path


def make_xdatcar(path: Path, *, frames: int, species: str = "H", n: int = 2) -> Path:
    """Write a tiny valid VASP-5 XDATCAR with ``frames`` Direct configurations."""

    path.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "test cell",
        "1.0",
        "10.0 0.0 0.0",
        "0.0 10.0 0.0",
        "0.0 0.0 10.0",
        species,
        str(n),
    ]
    body: list[str] = []
    for f in range(frames):
        body.append(f"Direct configuration=  {f + 1}")
        for i in range(n):
            x = 0.1 + 0.01 * f + 0.001 * i
            body.append(f"  {x:.8f}  {x:.8f}  {x:.8f}")
    path.write_text("\n".join(header + body) + "\n", encoding="utf-8")
    return path


def run_cli(args: list[str], cwd: Path) -> tuple[int, dict, str]:
    """Invoke the installed ``inamd`` CLI and parse its JSON stdout."""

    proc = subprocess.run(
        [sys.executable, "-m", "namd_launcher", *args],
        cwd=cwd,
        capture_output=True,
        text=True,
    )
    payload: dict = {}
    if proc.stdout.strip():
        try:
            payload = json.loads(proc.stdout)
        except json.JSONDecodeError:
            payload = {"_raw": proc.stdout}
    return proc.returncode, payload, proc.stderr


AXES = {"x": 0, "y": 1, "z": 2}


def slab_cell(axis: str, *, vacuum_length: float = 30.0, lateral: float = 12.0) -> list[float]:
    """Orthorhombic cell that is long along ``axis`` and compact across it."""

    cell = [lateral, lateral, lateral]
    cell[AXES[axis]] = vacuum_length
    return cell


def slab_coordinates(axis: str, *, layers: int = 12, slab_fraction: float = 0.35) -> list[tuple[float, float, float]]:
    """Fractional coordinates of a slab with vacuum along ``axis`` only.

    Ions are confined to ``slab_fraction`` of the cell along ``axis`` and spread
    densely across the other two, so that ``axis`` is the *only* direction with
    a detectable vacuum gap.
    """

    index = AXES[axis]
    others = [i for i in (0, 1, 2) if i != index]
    coords = []
    for layer in range(layers):
        point = [0.0, 0.0, 0.0]
        point[index] = 0.05 + slab_fraction * layer / max(layers - 1, 1)
        point[others[0]] = layer / layers
        point[others[1]] = ((layer * 7) % layers) / layers
        coords.append((point[0], point[1], point[2]))
    return coords


def make_slab_xdatcar(
    path: Path,
    *,
    frames: int = 4,
    axis: str = "z",
    layers: int = 12,
    species: str = "H",
) -> Path:
    """Write an XDATCAR whose only vacuum direction is ``axis``."""

    cell = slab_cell(axis)
    coords = slab_coordinates(axis, layers=layers)
    header = [
        "slab",
        "1.0",
        f"{cell[0]:.8f} 0.0 0.0",
        f"0.0 {cell[1]:.8f} 0.0",
        f"0.0 0.0 {cell[2]:.8f}",
        species,
        str(len(coords)),
    ]
    body: list[str] = []
    for frame in range(frames):
        body.append(f"Direct configuration=  {frame + 1}")
        for x, y, z in coords:
            body.append(f"  {x + 0.001 * frame:.8f}  {y:.8f}  {z:.8f}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(header + body) + "\n", encoding="utf-8")
    return path


def make_locpot(
    path: Path,
    poscar_text: str,
    *,
    axis: str = "z",
    slope: float = 0.0,
    offset: float = -3.0,
    shape: tuple[int, int, int] = (12, 12, 60),
    trailer: bool = True,
) -> Path:
    """Synthetic LOCPOT: a potential that ramps linearly along ``axis``.

    ``slope`` is in eV/Angstrom, so a planar average along ``axis`` must return
    exactly that slope -- which is what makes it a usable fixture for checking
    both the Fortran grid ordering and the field read-back.
    """

    import numpy as np

    lines = poscar_text.splitlines()
    scale = float(lines[1].split()[0])
    lattice = [[float(v) for v in lines[i].split()[:3]] for i in (2, 3, 4)]
    index = AXES[axis]
    length = scale * sum(component**2 for component in lattice[index]) ** 0.5

    ngx, ngy, ngz = shape
    grid = np.zeros((ngx, ngy, ngz))
    count = shape[index]
    for step in range(count):
        position = step * length / count
        value = offset + slope * position
        if index == 0:
            grid[step, :, :] = value
        elif index == 1:
            grid[:, step, :] = value
        else:
            grid[:, :, step] = value

    flat = grid.flatten(order="F")  # VASP writes x fastest
    out = list(lines) + ["", f"{ngx} {ngy} {ngz}"]
    for start in range(0, flat.size, 5):
        out.append(" ".join(f"{value:.8E}" for value in flat[start : start + 5]))
    if trailer:
        # CHGCAR-style augmentation trailer: the reader must stop before it.
        out += ["augmentation occupancies 1 4", "0.1 0.2 0.3 0.4"]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(out) + "\n", encoding="utf-8")
    return path
