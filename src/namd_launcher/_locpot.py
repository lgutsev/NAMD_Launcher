"""Planar-averaged electrostatic potential from a VASP ``LOCPOT``.

Used by the optional ``efield`` stage so a user can *see* the applied field
before committing thousands of snapshot SCFs to it: the planar average along
the vacuum axis shows both the sawtooth discontinuity introduced by the dipole
correction and the slope of the applied field in the vacuum region.

The launcher never interprets the sign for you. It reports the measured
potentials and their difference; deciding which sign drives electrons toward
the acceptor is the user's job, from this profile. See
``docs/external_fields.md``.

``LOCPOT`` layout (written when ``LVHAR = .TRUE.`` or ``LVTOT = .TRUE.``)::

    <POSCAR header, including the coordinate block>
    <blank line>
    NGX NGY NGZ
    <NGX*NGY*NGZ values, x fastest, then y, then z>
    [optional augmentation block -- ignored]

Values are the local potential in eV (unlike ``CHGCAR``, ``LOCPOT`` is not
multiplied by the cell volume).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from ._xdatcar import Poscar, parse_poscar_lines

AXIS_INDEX = {"x": 0, "y": 1, "z": 2}
AXIS_NAME = {0: "x", 1: "y", 2: "z"}


@dataclass(frozen=True)
class Locpot:
    """A parsed ``LOCPOT``: the structure header plus the potential grid."""

    poscar: Poscar
    values: np.ndarray  # shape (ngx, ngy, ngz), eV

    @property
    def shape(self) -> tuple[int, int, int]:
        return (int(self.values.shape[0]), int(self.values.shape[1]), int(self.values.shape[2]))


def read_locpot(path: str | Path) -> Locpot:
    """Parse a ``LOCPOT`` into its POSCAR header and an (NGX, NGY, NGZ) grid."""

    target = Path(path)
    lines = target.read_text(encoding="utf-8", errors="ignore").splitlines()
    poscar = parse_poscar_lines(lines, where=str(target))

    index = poscar.body_start
    while index < len(lines) and not lines[index].strip():
        index += 1
    if index >= len(lines):
        raise ValueError(f"{target}: no grid dimensions after the coordinate block")
    dims = lines[index].split()
    if len(dims) != 3:
        raise ValueError(f"{target}: expected 'NGX NGY NGZ' after the coordinates, got {lines[index]!r}")
    try:
        ngx, ngy, ngz = (int(token) for token in dims)
    except ValueError as exc:
        raise ValueError(f"{target}: malformed grid dimensions {lines[index]!r}") from exc
    if min(ngx, ngy, ngz) < 1:
        raise ValueError(f"{target}: non-positive grid dimensions {(ngx, ngy, ngz)}")

    wanted = ngx * ngy * ngz
    flat: list[float] = []
    index += 1
    while index < len(lines) and len(flat) < wanted:
        for token in lines[index].split():
            try:
                flat.append(float(token))
            except ValueError:
                # An augmentation-occupancy block (or any other trailer) starts
                # with a word; everything we need has already been read.
                break
            if len(flat) == wanted:
                break
        index += 1
    if len(flat) < wanted:
        raise ValueError(f"{target}: grid truncated ({len(flat)}/{wanted} values for {(ngx, ngy, ngz)})")

    # VASP writes the grid with the x index varying fastest -> Fortran order.
    values = np.asarray(flat, dtype=float).reshape((ngx, ngy, ngz), order="F")
    return Locpot(poscar=poscar, values=values)


def axis_index(axis: str | int) -> int:
    """Normalise ``"x"`` / ``"y"`` / ``"z"`` (or 0/1/2) to a grid axis index."""

    if isinstance(axis, int):
        if axis not in (0, 1, 2):
            raise ValueError(f"axis must be 0, 1 or 2 (got {axis})")
        return axis
    key = str(axis).strip().lower()
    if key not in AXIS_INDEX:
        raise ValueError(f"axis must be one of x, y, z (got {axis!r})")
    return AXIS_INDEX[key]


def planar_average(locpot: Locpot, axis: str | int) -> tuple[np.ndarray, np.ndarray]:
    """Average the potential over the two planes perpendicular to ``axis``.

    Returns ``(positions_angstrom, potential_ev)``, both 1-D and of length
    ``NG<axis>``. Positions run from 0 up to (not including) the axis length.
    """

    index = axis_index(axis)
    others = tuple(i for i in (0, 1, 2) if i != index)
    average = locpot.values.mean(axis=others)
    count = int(average.shape[0])
    length = locpot.poscar.axis_length(index)
    positions = np.arange(count, dtype=float) * (length / count)
    return positions, average


def vacuum_window(poscar: Poscar, axis: str | int) -> dict[str, float]:
    """Largest ion-free stretch along ``axis``, found cyclically.

    This is a *centre-to-centre* gap: it ignores atomic radii and so slightly
    overestimates the true vacuum. It is good enough to answer the only
    question asked of it, namely whether this is a slab at all.
    """

    index = axis_index(axis)
    length = poscar.axis_length(index)
    fractional = sorted((coord[index] % 1.0) for coord in poscar.coords)
    if not fractional:
        raise ValueError("cannot locate a vacuum region in a structure with no ions")
    if len(fractional) == 1:
        start, width = fractional[0], 1.0
    else:
        gaps = [(fractional[i + 1] - fractional[i], fractional[i]) for i in range(len(fractional) - 1)]
        gaps.append((fractional[0] + 1.0 - fractional[-1], fractional[-1]))  # wraps the cell boundary
        width, start = max(gaps)
    return {
        "start_fraction": float(start),
        "width_fraction": float(width),
        "gap_angstrom": float(width * length),
        "axis_length_angstrom": float(length),
    }


def potential_profile(locpot: Locpot, axis: str | int) -> dict[str, Any]:
    """Summarise the planar-averaged potential across the vacuum region.

    Reports the potential just inside each edge of the vacuum, their
    difference, and the slope fitted across the middle of the vacuum (the
    magnitude of the applied field as VASP actually realised it, in
    eV/Angstrom). All of it is *evidence for the user*: this function
    deliberately does not say which sign is "forward".
    """

    index = axis_index(axis)
    positions, average = planar_average(locpot, index)
    window = vacuum_window(locpot.poscar, index)
    count = int(average.shape[0])
    length = window["axis_length_angstrom"]
    start = window["start_fraction"]
    width = window["width_fraction"]

    def sample(fraction_through: float) -> tuple[float, float]:
        """Position (Angstrom, unwrapped) and potential at a point in the vacuum."""

        fractional = (start + fraction_through * width) % 1.0
        grid = int(round(fractional * count)) % count
        return float((start + fraction_through * width) * length), float(average[grid])

    low_position, low_value = sample(0.10)
    high_position, high_value = sample(0.90)

    # Fit the central 60 % of the vacuum: away from the slab surfaces the
    # planar average should be a straight line whose slope is the field.
    samples = [sample(0.20 + 0.60 * step / 39.0) for step in range(40)]
    distances = np.asarray([point[0] for point in samples], dtype=float)
    potentials = np.asarray([point[1] for point in samples], dtype=float)
    slope, intercept = np.polyfit(distances, potentials, 1)
    residual = float(np.max(np.abs(potentials - (slope * distances + intercept))))

    return {
        "axis": AXIS_NAME[index],
        "grid_points": count,
        "axis_length_angstrom": round(length, 6),
        "vacuum_gap_angstrom": round(window["gap_angstrom"], 4),
        "vacuum_start_angstrom": round(start * length, 4),
        "sample_low": {"position_angstrom": round(low_position, 4), "potential_ev": round(low_value, 6)},
        "sample_high": {"position_angstrom": round(high_position, 4), "potential_ev": round(high_value, 6)},
        "delta_ev": round(high_value - low_value, 6),
        "vacuum_slope_ev_per_angstrom": round(float(slope), 6),
        "vacuum_fit_max_residual_ev": round(residual, 6),
        "interpretation": (
            "LOCPOT stores the local potential seen by an electron (eV), so electrons are driven toward "
            "LOWER values. Compare vacuum_slope_ev_per_angstrom against the requested EFIELD magnitude, "
            "and locate the acceptor along this axis yourself, before assigning any physical meaning to "
            "the 'plus' / 'minus' branch labels."
        ),
    }


def write_planar_average(
    path: str | Path,
    positions: np.ndarray,
    values: np.ndarray,
    *,
    comment: str = "",
) -> Path:
    """Write a two-column ``position(Angstrom)  potential(eV)`` table."""

    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    header = ["# planar-averaged local potential from LOCPOT"]
    if comment:
        header.extend(f"# {line}" for line in comment.splitlines())
    header.append("# position_angstrom\tpotential_eV")
    body = "\n".join(f"{p:.6f}\t{v:.8f}" for p, v in zip(positions, values, strict=True))
    out.write_text("\n".join(header) + "\n" + body + "\n", encoding="utf-8")
    return out


def plot_planar_average(
    path: str | Path,
    positions: np.ndarray,
    values: np.ndarray,
    *,
    title: str = "",
    axis_label: str = "z",
) -> dict[str, Any]:
    """Optional PNG of the profile; skipped cleanly when matplotlib is absent."""

    try:
        import matplotlib

        matplotlib.use("agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return {"status": "skipped", "reason": "matplotlib not installed (pip install 'namdforge[report]')"}

    figure, axes = plt.subplots(figsize=(7, 4))
    axes.plot(positions, values, lw=1.2)
    axes.set_xlabel(f"{axis_label} (Angstrom)")
    axes.set_ylabel("planar-averaged local potential (eV)")
    if title:
        axes.set_title(title, fontsize="medium")
    axes.grid(color="lightgray", ls="--", lw=0.5)
    figure.tight_layout()
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=200)
    plt.close(figure)
    return {"status": "written", "plot": str(out)}
