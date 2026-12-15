# External fields in NAMD Launcher

There are three distinct things a person can mean by "NAMD with a field". This
page separates them, because they answer different questions and are **not**
interchangeable.

| | what it is | what it changes | status here |
|---|---|---|---|
| **A** | **Zero-field NAMD** | nothing -- the existing production workflow | **supported, production** |
| **B** | **Static VASP field** | field-polarized KS states / NACs on an existing nuclear trajectory | opt-in, future testing (`inamd efield`) |
| **C** | **Time-dependent NAMD field** | a field coupling introduced into the NAMD Hamiltonian | research preview (`inamd lmi`, see [namd-lmi.md](namd-lmi.md)) |

Nothing on this page runs by default. A campaign with no `external_field:`
block is **byte-identical** to the launcher as it behaved before any of this
existed: same plan, same audit, same INCARs, same directories.

---

## A. Zero-field NAMD

The existing production workflow, unchanged:

```
VASP AIMD -> snapshot WAVECARs -> CA-NAC -> dephasing / INICON -> Hefei-NAMD -> SHPROP
```

See [workflow.md](workflow.md). Everything below is optional and additive.

## B. Static VASP field

Take the nuclear trajectory that has **already** been computed and sliced into
`snapshots/001..NNN/`, and recompute the electronic structure of those *same*
geometries under a static electric field applied along an explicitly declared
vacuum axis, using VASP's `EFIELD` with the `LDIPOL`/`IDIPOL` sawtooth dipole
correction.

- The geometries are reused verbatim. **No biased AIMD is generated** -- a
  campaign that asks for it is refused.
- Every other electronic-structure setting is inherited from the parent
  `snapshots/INCAR`, so the field is the only difference between branches.
- Appropriate future option for slab/vacuum bias studies.

## C. Time-dependent NAMD field

Leave the KS states as the zero-field workflow produced them, and add a
time-dependent light-matter coupling to the NAMD Hamiltonian,
`H(t) = H_0(t) + H_field(t)`. Appropriate for exploratory / light-driven
dynamics. Documented in [namd-lmi.md](namd-lmi.md); not implemented.

---

## B and C are not interchangeable

This is the single most important statement on this page.

- **B repolarises the orbitals.** Every Kohn-Sham state is recomputed
  self-consistently in the presence of the static potential, so the states,
  their energies, their spatial character and the NACs between them all
  respond to the field.
- **C does not touch the orbitals.** It takes the zero-field states as a fixed
  basis and adds a time-dependent coupling between them.

A static bias expressed through C is therefore *not* the same calculation as B,
and a light pulse expressed through B is not possible at all. Do not substitute
one for the other, and do not compare results from the two as though they were
the same observable.

Neither one, on its own, is a device-level transport simulation.

---

## Scientific motivation

In finite interfacial NAMD models containing a limited number of explicit
acceptor molecules, zero-field simulations are primarily suited to establishing
whether an interfacial transfer pathway is **dynamically accessible**. An
external-field workflow may subsequently be used to test whether an
extraction-oriented electrostatic driving force changes the **probability or
directionality** of population transfer. Such calculations should not
automatically be interpreted as complete device-level transport simulations.

### Intended future observable

The comparison this pathway is built for is the acceptor population under the
three field branches,

```
P_PCBM(t; +E),    P_PCBM(t; 0),    P_PCBM(t; -E)
```

together with event-resolved quantities such as

```
Delta P_BCF  < 0        (donor state depopulates)
Delta P_PCBM > 0        (acceptor state populates)
```

None of this has been computed. It describes what the workflow is *for*, not
what has been shown.

---

## Recommended production protocol (static bias)

Do not start by preparing thousands of biased frames. In order:

```
1. Select representative 20-50-frame window.
2. Prepare E = 0, +E, -E.
3. Verify LOCPOT / field orientation.
4. Check state ordering and fragment character.
5. Compute NACs.
6. Run short NAMD comparison.
7. Only then expand to the full trajectory.
```

Steps 1-3 are what `inamd efield` is built to make cheap. Step 4 is
`inamd ksplot` on the biased branches: a static field can reorder states and
change which fragment a given band index belongs to, which silently invalidates
a fixed `bmin`/`bmax` window. Steps 5-7 are the existing pipeline pointed at a
biased branch.

---

## The sign convention is yours to establish

**The launcher does not decide which sign drives electrons toward PCBM.**

`B_field_plus` and `B_field_minus` name the **sign of the VASP `EFIELD` tag**
and nothing more. The mapping from that sign to a physical direction depends on
VASP's internal convention and on how your slab is oriented in the cell, and it
is not something to take on trust from any documentation -- including this page.

Until you verify it and record the result, the `efield` audit refuses to report
`PASS`:

```yaml
external_field:
  sign_convention_verified: false   # you flip this, after step 3 below
```

### How to verify it

1. **Prepare one frame per branch and a LOCPOT single point.**

   ```bash
   inamd efield prepare --frame 1
   inamd efield locpot --frame 1
   ```

   This writes, per branch, a `locpot_check/001/` directory whose INCAR is the
   branch INCAR plus `LVHAR = .TRUE.`, `LWAVE = .FALSE.`, `NSW = 0`, together
   with a job script and a standalone `planar_average.py`.

2. **Run those single points**, then re-run `inamd efield locpot --frame 1
   --force`. With a `LOCPOT` present, the launcher planar-averages it along the
   vacuum axis and reports:

   | field | meaning |
   |---|---|
   | `vacuum_slope_ev_per_angstrom` | the field VASP actually realised, fitted across the middle of the vacuum |
   | `sample_low` / `sample_high` | the planar-averaged potential just inside each edge of the vacuum |
   | `delta_ev` | the difference between them |
   | `vacuum_fit_max_residual_ev` | how straight the vacuum region actually is |

   It also flags the two failure modes worth catching early: a measured slope
   that disagrees with the requested `EFIELD` by more than 25 % (usually a
   `LDIPOL`/`IDIPOL` problem), and a vacuum region that is not linear (usually
   too thin, or a slab that is not centred).

3. **Read off the direction yourself.** `LOCPOT` holds the local potential seen
   by an electron, in eV -- this is the same quantity used for work functions,
   where `phi = V_vacuum - E_Fermi`. Electrons are therefore driven toward
   **lower** `LOCPOT` values. So:

   - find where the acceptor (PCBM) sits along the vacuum axis, from the
     fractional coordinates in the POSCAR;
   - compare the planar-averaged profiles of `B_field_plus` and
     `B_field_minus`;
   - the branch whose profile is *lower* on the acceptor side is the one that
     drives electrons toward the acceptor.

4. **Record it.** Set `sign_convention_verified: true`, and write down in your
   own notes which branch is the extraction-oriented one. Repeat the check if
   you change the cell, the axis, or the VASP version.

With `LDIPOL = .TRUE.` you should also see the dipole-correction discontinuity
(a sawtooth step) somewhere in the vacuum. Its presence is the visual
confirmation that the correction is switched on and that the slab is not
interacting with its periodic images through the field.

---

## Configuration

Add an `external_field:` block to `namd_campaign.yaml`. Absent, empty, or
`mode: none` all mean "inert".

```yaml
external_field:
  mode: static_vasp            # none (default) | static_vasp
  vacuum_axis: z               # REQUIRED. x | y | z. Never inferred.
  efield: 0.010                # MAGNITUDE, eV/Angstrom. The sign comes from the branch.
  branches: [minus, zero, plus]
  ldipol: true
  idipol: 3                    # optional; must agree with vacuum_axis
  dipol: [0.5, 0.5, 0.75]      # optional; fractional dipole centre
  frames: [1, 40]              # null = all; [first, last]; or a single integer
  directory_prefix: B_field    # -> B_field_minus / B_field_zero / B_field_plus
  sign_convention_verified: false
```

| key | default | meaning |
|---|---|---|
| `mode` | `none` | `static_vasp` enables pathway B. Anything else leaves the campaign untouched. |
| `vacuum_axis` | *(required)* | `x`, `y` or `z`. **Never defaulted** -- the vacuum direction is not guessed. |
| `efield` | `0.0` | Field magnitude in eV/Angstrom. Must be positive unless only the `zero` branch is configured. |
| `branches` | all three | Any non-empty subset of `minus`, `zero`, `plus`. |
| `ldipol` | `true` | `LDIPOL`. Disabling it is refused unless `allow_ldipol_false`. |
| `idipol` | derived | `IDIPOL`. Derived from `vacuum_axis`; an explicit value that disagrees is refused. |
| `dipol` | `null` | `DIPOL`, the dipole centre. Recommended for a slab. |
| `frames` | `null` | The field-validation window. `null` is the whole trajectory. |
| `directory_prefix` | `B_field` | Branch directory prefix. |
| `reuse_geometry` | `true` | Must stay true; `false` would require biased AIMD, which is refused. |
| `biased_aimd` | `false` | Explicitly refused. Out of scope. |
| `warn_efield` | `0.05` | Above this magnitude, warn loudly. |
| `refuse_efield` | `0.5` | Above this magnitude, refuse. |
| `min_vacuum_angstrom` | `5.0` | Minimum ion-free gap along the axis for the geometry to count as a slab. |
| `allow_no_vacuum` | `false` | Downgrades the no-vacuum refusal to a warning. |
| `allow_ldipol_false` | `false` | Downgrades the `LDIPOL` refusal to a warning. |
| `incar_extra` | `{}` | Extra INCAR tags, applied last. |
| `sign_convention_verified` | `false` | You set this, after the LOCPOT check. The audit cannot reach `PASS` until you do. |

### Vacuum axis and IDIPOL

| `vacuum_axis` | `IDIPOL` | lattice vector |
|---|---|---|
| `x` | 1 | first |
| `y` | 2 | second |
| `z` | 3 | third |

`IDIPOL` selects a **lattice vector**, not a Cartesian direction. For the usual
axis-aligned slab cell the two coincide, and the launcher warns when the cell is
not axis-aligned or not orthogonal along the chosen axis -- in that case the
`x`/`y`/`z` label may not mean what you assume, and neither the dipole
correction nor the planar average is on safe ground.

### Field magnitudes

| eV/Angstrom | V/m | comment |
|---|---|---|
| 0.001 | 1e7 | comparable to built-in fields in an organic photovoltaic device |
| 0.010 | 1e8 | strong, but a common choice in slab calculations |
| 0.050 | 5e8 | very strong -- `warn_efield`, flagged loudly |
| 0.500 | 5e9 | unphysical for this purpose -- `refuse_efield`, refused |

The launcher also computes the potential drop across the cell along the field
axis, `dV = EFIELD x L`, and compares it with the mean band gap from
`inamd ksplot` when that has been run. If `dV` approaches the gap you get a
warning; if it exceeds it you get a loud one, because at that point the field
drives charge across the gap and you are looking at a field-induced leakage
artefact rather than a bias.

---

## Refusals and warnings

The stage **refuses** (exit code 2, `SafetyError` or `ConfigurationError`) when:

- `mode` is not `none` and `vacuum_axis` is missing or not `x`/`y`/`z`;
- `idipol` disagrees with `vacuum_axis`;
- `ldipol` is `false` (unless `allow_ldipol_false`);
- no vacuum/slab geometry is detected along the chosen axis (unless
  `allow_no_vacuum`);
- the field magnitude exceeds `refuse_efield`;
- `biased_aimd: true` or `reuse_geometry: false` -- both out of scope;
- the snapshots have not been prepared, or the frame window is out of range;
- a branch directory already exists and `--force` was not given.

It **warns** loudly -- in the banner, the manifest and the audit -- when:

- the magnitude exceeds `warn_efield`;
- `dV` approaches or exceeds the band gap;
- `dipol` is unset while `LDIPOL` is on;
- the cell is not axis-aligned, or not orthogonal along the field axis;
- an escape hatch was used;
- **the sign convention has not been verified.**

---

## Usage

```bash
# 1. validate and see exactly what would happen -- writes nothing
inamd efield plan

# 2. small validation window first (protocol step 1)
inamd efield prepare --frames 1 40

# 3. verify the field orientation on one frame (protocol step 3)
inamd efield locpot --frame 1
#    ... run the prepared single points ...
inamd efield locpot --frame 1 --force

# 4. only after that: the biased single points
inamd efield launch --chunk 50            # dry run
inamd efield launch --chunk 50 --execute

inamd efield audit
```

Every subcommand prints one JSON object to stdout; the banner goes to stderr so
stdout stays machine-parseable.

### The dry-run banner

`inamd efield plan` and `inamd efield prepare` print this before anything
happens, once per branch:

```
--- B_field_plus ---
External-field mode: STATIC_VASP
Vacuum axis: x
IDIPOL: 1
EFIELD: +0.010 eV/Å
LDIPOL: TRUE
Geometry source: existing trajectory
Biased AIMD: NO
Electronic structure will be recomputed: YES

Frames: 001-040 (40 of 500, validation window)
Field sign convention: UNVERIFIED - 'plus'/'minus' name the sign of the VASP EFIELD tag only.
Verify from the planar-averaged LOCPOT which sign drives electrons toward the acceptor (docs/external_fields.md).
```

Read it. It is the cheapest place to catch a wrong axis, a wrong sign, or a
field three orders of magnitude off.

### Layout

```
campaign root/
└─ efield/
   ├─ efield_manifest.json  efield_audit.{json,tsv,md}
   ├─ planar_average.py                     standalone LOCPOT tool
   ├─ B_field_minus/   INCAR (EFIELD = -E)  KPOINTS  POTCAR  branch_manifest.json
   │  ├─ 001/ ... NNN/                      POSCAR (copied from snapshots/) + linked inputs
   │  └─ locpot_check/001/                  LVHAR single point + job script
   ├─ B_field_zero/    INCAR (EFIELD = 0)   ...
   └─ B_field_plus/    INCAR (EFIELD = +E)  ...
```

The `zero` branch keeps `LDIPOL`/`IDIPOL` identical to the biased branches and
sets `EFIELD = 0.0`, so the only difference across branches is the field value.
It is a **dipole-corrected control**, not a plain unbiased calculation -- which
is what makes it the right baseline for `P_PCBM(t; 0)`.

---

## Out of scope

This work deliberately does **not**:

- rerun trajectory B, or any other trajectory;
- modify the current manuscript;
- claim that field-driven transfer has been demonstrated;
- generate biased AIMD (explicitly refused);
- replace the existing zero-field dynamic projection analysis;
- merge NAMD-LMI physics into the standard launcher without a clear opt-in
  boundary.

### Current scientific position

For the current paper, zero-bias NAMD is being used to determine whether
**BCF -> PCBM transfer is dynamically accessible**. Bias-dependent transfer is
future work. Nothing in this page has been run, and no field-dependent result
exists.
