"""Minimal, dependency-free VASP XDATCAR / POSCAR handling.

Only what the snapshot stage needs: read the ionic configurations from an
XDATCAR (or XDATCAR_FINAL), and write each one back as a VASP-5 Direct POSCAR.
ASE is used instead when it is installed and the file is unusual, but the
common case does not require it.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Trajectory:
    comment: str
    scale: float
    lattice: list[list[float]]
    species: list[str]
    counts: list[int]
    frames: list[list[list[float]]]  # frame -> ion -> [x, y, z] (fractional)

    @property
    def n_ions(self) -> int:
        return sum(self.counts)

    def __len__(self) -> int:
        return len(self.frames)


def _floats(line: str) -> list[float]:
    return [float(tok) for tok in line.split()]


def read_xdatcar(path: str | Path) -> Trajectory:
    """Parse an XDATCAR / XDATCAR_FINAL.

    Tolerates the well-known glitch where VASP writes a blank line instead of
    the ``Direct configuration=`` marker between frames (the ``sed`` fix in the
    CA-NAC tutorial), and a lattice that is re-printed every frame.
    """

    text = Path(path).read_text(encoding="utf-8", errors="ignore").splitlines()
    if len(text) < 8:
        raise ValueError(f"{path}: too short to be an XDATCAR")

    comment = text[0].strip()
    scale = float(text[1].split()[0])
    lattice = [_floats(text[2]), _floats(text[3]), _floats(text[4])]
    species = text[5].split()
    if not species or species[0][0].isdigit():
        raise ValueError(f"{path}: expected a VASP-5 species line at line 6, got {text[5]!r}")
    counts = [int(tok) for tok in text[6].split()]
    n_ions = sum(counts)

    frames: list[list[list[float]]] = []
    i = 7
    lines = text
    while i < len(lines):
        marker = lines[i].strip()
        i += 1
        if not marker:
            continue
        low = marker.lower()
        if low.startswith("direct configuration") or low in {"direct", "d"}:
            pass
        elif _looks_like_lattice_reprint(lines, i - 1, lattice):
            # A per-frame lattice re-print: skip its 5 header lines then expect
            # a Direct marker.
            i += 5
            if i < len(lines) and lines[i].strip().lower().startswith(("direct", "d")):
                i += 1
        else:
            # Treat a bare coordinate block (blank-line separated) as a frame:
            # step back one line so the loop below reads it.
            i -= 1
        coords: list[list[float]] = []
        for _ in range(n_ions):
            if i >= len(lines):
                break
            coords.append(_floats(lines[i])[:3])
            i += 1
        if len(coords) == n_ions:
            frames.append(coords)

    if not frames:
        raise ValueError(f"{path}: no ionic configurations found")
    return Trajectory(comment, scale, lattice, species, counts, frames)


def _looks_like_lattice_reprint(lines: list[str], idx: int, lattice: list[list[float]]) -> bool:
    try:
        return abs(float(lines[idx].split()[0]) - 1.0) < 1e-6 and len(lines[idx + 1].split()) == 3
    except (ValueError, IndexError):
        return False


def write_poscar(traj: Trajectory, frame_index: int, out_path: str | Path, *, comment: str | None = None) -> Path:
    """Write one frame as a VASP-5 Direct POSCAR."""

    frame = traj.frames[frame_index]
    lines = [
        comment or traj.comment or "snapshot",
        f"{traj.scale:.14f}".rstrip("0").rstrip(".") if traj.scale != 1.0 else "1.0",
    ]
    for row in traj.lattice:
        lines.append("  " + "  ".join(f"{value:.16f}" for value in row))
    lines.append("  " + "  ".join(traj.species))
    lines.append("  " + "  ".join(str(count) for count in traj.counts))
    lines.append("Direct")
    for xyz in frame:
        lines.append("  " + "  ".join(f"{value:.16f}" for value in xyz))
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


@dataclass(frozen=True)
class Poscar:
    """One VASP-5 POSCAR/CONTCAR (or the header block of a LOCPOT/CHGCAR)."""

    comment: str
    lattice: list[list[float]]  # already multiplied by the scaling factor (Angstrom)
    species: list[str]
    counts: list[int]
    coords: list[list[float]]  # fractional, one [x, y, z] per ion
    body_start: int  # index of the first line *after* the coordinate block

    @property
    def n_ions(self) -> int:
        return sum(self.counts)

    def axis_length(self, axis: int) -> float:
        """Length of lattice vector ``axis`` (0, 1, 2) in Angstrom."""

        return _norm(self.lattice[axis])


def _norm(vector: list[float]) -> float:
    return sum(component * component for component in vector) ** 0.5


def _determinant(matrix: list[list[float]]) -> float:
    (a, b, c), (d, e, f), (g, h, i) = matrix
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def _invert3(matrix: list[list[float]]) -> list[list[float]]:
    """Inverse of a 3x3 matrix, without numpy (used for Cartesian POSCARs)."""

    det = _determinant(matrix)
    if abs(det) < 1e-30:
        raise ValueError("singular lattice matrix")
    (a, b, c), (d, e, f), (g, h, i) = matrix
    cofactors = [
        [e * i - f * h, c * h - b * i, b * f - c * e],
        [f * g - d * i, a * i - c * g, c * d - a * f],
        [d * h - e * g, b * g - a * h, a * e - b * d],
    ]
    return [[value / det for value in row] for row in cofactors]


def parse_poscar_lines(lines: list[str], *, where: str = "<poscar>") -> Poscar:
    """Parse a POSCAR header from already-split lines.

    Shared by :func:`read_poscar` and the LOCPOT reader, which needs to know
    where the coordinate block ends so it can find the charge-density grid.
    """

    if len(lines) < 8:
        raise ValueError(f"{where}: too short to be a POSCAR")
    comment = lines[0].strip()
    scale = float(lines[1].split()[0])
    raw_lattice = [_floats(lines[2]), _floats(lines[3]), _floats(lines[4])]
    for row in raw_lattice:
        if len(row) < 3:
            raise ValueError(f"{where}: malformed lattice vector")
    if scale < 0:
        # A negative scaling factor is the target cell *volume* (VASP convention).
        volume = abs(_determinant(raw_lattice))
        if volume <= 0:
            raise ValueError(f"{where}: cannot apply a volume scaling factor to a degenerate cell")
        factor = (abs(scale) / volume) ** (1.0 / 3.0)
    else:
        factor = scale
    lattice = [[component * factor for component in row[:3]] for row in raw_lattice]

    species = lines[5].split()
    if not species or species[0][0].isdigit():
        raise ValueError(f"{where}: expected a VASP-5 species line at line 6, got {lines[5]!r}")
    counts = [int(token) for token in lines[6].split()]
    n_ions = sum(counts)

    index = 7
    if lines[index].strip()[:1].lower() == "s":  # Selective dynamics
        index += 1
    mode = lines[index].strip()[:1].lower()
    if mode not in {"d", "c", "k"}:
        raise ValueError(f"{where}: expected Direct/Cartesian at line {index + 1}, got {lines[index]!r}")
    index += 1

    coords: list[list[float]] = []
    for _ in range(n_ions):
        if index >= len(lines):
            raise ValueError(f"{where}: truncated coordinate block ({len(coords)}/{n_ions} ions)")
        coords.append(_floats(lines[index])[:3])
        index += 1

    if mode in {"c", "k"}:  # Cartesian -> fractional
        inverse = _invert3(lattice)
        coords = [
            [sum(xyz[k] * inverse[k][j] for k in range(3)) for j in range(3)]
            for xyz in ([value * factor for value in row] for row in coords)
        ]

    return Poscar(comment, lattice, species, counts, coords, index)


def read_poscar(path: str | Path) -> Poscar:
    """Read a VASP-5 POSCAR/CONTCAR into fractional coordinates."""

    target = Path(path)
    lines = target.read_text(encoding="utf-8", errors="ignore").splitlines()
    return parse_poscar_lines(lines, where=str(target))
