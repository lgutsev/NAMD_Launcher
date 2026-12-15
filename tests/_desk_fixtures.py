"""Synthetic inputs for the desk-helper commands (window, scf, render, hfnamd, env).

Everything is made up and tiny: no real trajectory, OUTCAR or POTCAR content.
"""

from __future__ import annotations

import json
from pathlib import Path

# A VASP-5 XDATCAR with 2 species, 3 atoms and N frames; the coordinates are
# distinct per frame so a wrong slice changes the sha256.


def write_xdatcar(path: Path, frames: int) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "synthetic slab",
        "           1",
        "     6.400000    0.000000    0.000000",
        "     0.000000    6.400000    0.000000",
        "     0.000000    0.000000   30.000000",
        "   Pb   I",
        "     1     2",
    ]
    for f in range(1, frames + 1):
        lines.append(f"Direct configuration={f:6d}")
        for i in range(3):
            x = 0.1 + 0.001 * f + 0.1 * i
            lines.append(f"  {x:.8f}  {x / 2:.8f}  {0.3 + x / 10:.8f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return path


SPECIES_POSCAR = """synthetic
1.0
6.4 0 0
0 6.4 0
0 0 30
Pb I C H
1 2 1 2
Direct
0 0 0
0.5 0.5 0.5
0.5 0 0
0 0.5 0
0.1 0.1 0.1
0.2 0.2 0.2
"""


def _eigenval(vbm: int, gap: float, nbands: int = 8) -> str:
    head = ["   6   6   1   1", "  0.1E+02  0.6E-09  0.6E-09  0.3E-08  0.5E-15", "  0.1E-03", "  CAR", " synthetic"]
    head.append(f"     {2 * vbm}     1     {nbands}")
    head += ["", "  0.0000000E+00  0.0000000E+00  0.0000000E+00  0.1000000E+01"]
    rows = []
    for b in range(1, nbands + 1):
        energy = -3.0 + 0.1 * b if b <= vbm else -3.0 + 0.1 * vbm + gap + 0.1 * (b - vbm - 1)
        occ = 1.0 if b <= vbm else 0.0
        rows.append(f"  {b:4d}  {energy:12.6f}  {occ:9.6f}")
    return "\n".join(head + rows) + "\n"


def _procar(nbands: int, nions: int = 6) -> str:
    out = [
        "PROCAR lm decomposed",
        f"# of k-points:    1         # of bands:  {nbands}         # of ions:   {nions}",
        "",
    ]
    out.append(" k-point     1 :    0.00000000 0.00000000 0.00000000     weight = 1.00000000")
    out.append("")
    for b in range(1, nbands + 1):
        out.append(f"band   {b} # energy  -1.00000000 # occ.  1.00000000")
        out.append("")
        out.append("ion      s     py     pz     px    dxy    dyz    dz2    dxz  x2-y2    tot")
        for ion in range(1, nions + 1):
            weight = 0.1 * ((ion + b) % 4 + 1)
            out.append(f"    {ion}  0.000  0.000  0.000  0.000  0.000  0.000  0.000  0.000  0.000  {weight:.3f}")
        out.append("tot    0.000  0.000  0.000  0.000  0.000  0.000  0.000  0.000  0.000  1.000")
        out.append("")
    return "\n".join(out) + "\n"


def write_scf_frames(snapshots: Path, vbm: int = 4) -> Path:
    """Frames 001 (converged), 002 (converged, larger gap), 003 (incomplete), 004 (no OUTCAR)."""

    for k, gap, state in ((1, 1.5, "converged"), (2, 1.7, "converged"), (3, 1.6, "incomplete"), (4, 0, "none")):
        folder = snapshots / f"{k:03d}"
        folder.mkdir(parents=True, exist_ok=True)
        if state == "none":
            continue
        outcar = [" NBANDS=        8", " NELECT =       8.0000", " E-fermi :  -2.5000"]
        if state == "converged":
            outcar += [
                "----------- aborting loop because EDIFF is reached -----------",
                " General timing and accounting informations for this job:",
                f"                            Elapsed time (sec):      {100.5 * k:.3f}",
                f"                    Maximum memory used (kb):      {2000.0 * k:.2f}",
            ]
        (folder / "OUTCAR").write_text("\n".join(outcar) + "\n", encoding="utf-8")
        (folder / "OSZICAR").write_text("DAV:   1  0.1\nDAV:   2  0.2\nRMM:   3  0.3\n   1 F= -1.0\n", encoding="utf-8")
        (folder / "EIGENVAL").write_text(_eigenval(vbm, gap), encoding="utf-8")
        (folder / "PROCAR").write_text(_procar(8), encoding="utf-8")
        (folder / "POSCAR").write_text(SPECIES_POSCAR, encoding="utf-8")
        (folder / "WAVECAR").write_bytes(b"\0" * (1024 * k))
    return snapshots


TEMPLATE = """# window @ID@ (@SYSTEM@ @WINDOW@), @T0@-@T1@ ps
bands: {vbm: @VBM@, cbm: @CBM@, nelect: @NELECT@}
nac: {bmin: @BMIN@, bmax: @BMAX@, bmin_stored: @BMIN_STORED@, bmax_stored: @BMAX_STORED@}
inicon: {seed: @SEED@, band_min: @CBM@, band_max: @BMAX@}
namd: {bmin: @BMIN@, bmax: @BMAX@}
"""


def window_entry(**override) -> dict:
    entry = {
        "id": "sys_w1",
        "system": "sys",
        "window": "w1",
        "times_ps": [250.001, 250.5],
        "nelect": 1458,
        "vbm": 729,
        "cbm": 730,
        "bmin": 729,
        "bmax": 731,
        "bmin_stored": 679,
        "bmax_stored": 780,
        "inicon_seed": 20261215,
    }
    entry.update(override)
    return entry


def write_window_table(path: Path, *entries: dict) -> Path:
    path.write_text(json.dumps({"windows": list(entries or [window_entry()])}, indent=1), encoding="utf-8")
    return path
