# NAMD-LMI research preview (time-dependent external field)

> **Support level: research preview. Not implemented, not part of the
> production pipeline.** `inamd lmi {status,plan,validate,export}` documents and
> schema-checks this pathway so it can be scoped. It computes nothing, submits
> nothing, and bundles no engine.

This is **pathway C** of [external_fields.md](external_fields.md). Read that
page first: it explains why this is not interchangeable with the static VASP
slab bias (pathway B).

## The Hamiltonian extension

The existing workflow already builds a time-dependent Hamiltonian along the
classical nuclear path: Kohn-Sham eigenvalues on the diagonal (`EIGTXT`) and
non-adiabatic couplings off it (`NATXT`). Call that `H_0(t)`.

This pathway adds a second term,

```
H(t) = H_0(t) + H_field(t)
```

where `H_field(t)` couples the KS states to an external electromagnetic field.
Two standard gauges:

- **Length gauge** — `H_field,ij(t) = -e E(t) . <i|r|j>`, requiring transition
  dipole matrix elements between the active states.
- **Velocity gauge** — `H_field,ij(t) = (e/m) A(t) . <i|p|j>`, requiring
  momentum matrix elements, with `A(t)` the vector potential of the same field.

A caveat that matters for a periodic slab: the position operator `r` is
ill-defined under periodic boundary conditions, so practical implementations do
not evaluate `<i|r|j>` directly. They obtain the dipole from the momentum
matrix elements (via `<i|r|j> = <i|p|j> / (i m omega_ij)` away from
degeneracies) or from the k-derivative of the orbitals. Any implementation you
adopt should state which route it takes.

**What this is not.** The KS states themselves are unchanged — they are the
zero-field orbitals the existing workflow already produced. The field enters as
a coupling between them, not by repolarising them. That is precisely the
difference from pathway B, where every state is recomputed self-consistently in
the static potential.

## User-defined E(t)

The schema supports three shapes, in `lmi/lmi_field.yaml`:

| `kind` | E(t) | required |
|---|---|---|
| `zero` | `0` | — |
| `cw` | `s A cos(omega t + phi)` | `photon_energy_ev` |
| `gaussian_pulse` | `s A exp(-4 ln2 (t-t0)^2 / fwhm^2) cos(omega (t-t0) + phi)` | `photon_energy_ev`, `fwhm_fs`, `t0_fs` |

with `omega = photon_energy_ev / hbar` (hbar = 0.6582119569 eV fs), `s` the
`sign` (`+1` or `-1`), and `A` the amplitude in eV/Angstrom. Reversing `sign`
(or `polarization`) reverses the field direction; for an oscillatory field that
is equivalent to a pi phase shift.

`namd_launcher.lmi.field_amplitude(config, t_fs)` evaluates E(t) so the waveform
can be plotted and checked before it is handed to any engine. The validated
config also reports `optical_period_fs`, because **the electronic time step must
resolve the optical period, not just the nuclear `POTIM`**. For a 1.60 eV photon
the period is 2.58 fs, so `NELM` (electronic sub-steps per nuclear step) has to
rise accordingly — a 1 fs nuclear step with too few sub-steps will simply
integrate the field wrong.

### Three example configurations

`inamd lmi export` writes `lmi/lmi_field.yaml` containing, as separate YAML
documents:

1. **zero field** — the control. Must reproduce the existing zero-field result
   exactly; this is the first thing to verify.
2. **a finite time-dependent field** — a Gaussian pulse at 1.60 eV.
3. **reversed field direction** — identical to (2) with `sign: -1`.

All three ship with `enabled: false`. Validate them with `inamd lmi validate`.

## What carries over, and what does not

### Reusable from the existing VASP / Hefei-NAMD workflow

| item | status |
|---|---|
| AIMD trajectory (`XDATCAR`) | unchanged — the classical path is the same |
| snapshot `WAVECAR`s | unchanged — the same zero-field KS states |
| `nac/EIGTXT` | unchanged — `H_0(t)` diagonal |
| `nac/NATXT` | unchanged — the non-adiabatic (nuclear) coupling |
| `nac/INICON` | unchanged — initial conditions |
| `nac/DEPHTIME` | unchanged for DISH |
| band window (`bmin`/`bmax`) | reused — the field term must use the **same** active window |

### Additionally required

- **Light-matter matrix elements.** Per-frame transition dipole (length gauge)
  or momentum (velocity gauge) matrix elements between the active KS states.
  VASP can supply the k-derivative of the orbitals (`WAVEDER`, via
  `LOPTICS = .TRUE.`), or they can be evaluated from the snapshot `WAVECAR`s
  with `vaspwfc`-style tooling. Either way this is an **extra calculation per
  snapshot** that the current pipeline does not perform.
- **Phase and state-ordering consistency.** The matrix elements must follow the
  same phase convention and band ordering that CA-NAC applied when it wrote
  `NATXT`/`EIGTXT`. A mismatch yields a Hamiltonian with the right dimensions
  and the wrong physics — the same class of error described in
  [n2amd.md](n2amd.md).
- **A propagator that resolves the field**, as above.
- **An engine that implements the coupling.** NAMD Launcher does not implement
  light-matter dynamics. NAMD-LMI or an equivalent light-matter-interaction
  Hamiltonian implementation must supply it. *We have not verified a specific
  public repository under that name; treat the engine as something you select
  and validate yourself rather than something this launcher resolves.*
- **A zero-field regression.** With `E(t) = 0` the pathway must reproduce the
  existing zero-field result. Run that before interpreting any finite field.

## Do not sell a DC field as a device bias

A constant (DC) field expressed through this time-dependent coupling **must not
be advertised as equivalent to a device bias** without further validation.

The reason is structural, not a matter of degree: the coupling perturbs a fixed
set of zero-field KS states. It does not repolarise those states, it does not
redistribute charge self-consistently, and it does not establish the
electrostatic potential profile that a real bias imposes across a slab and its
vacuum. The DC limit of an optical coupling is a mathematical limit, not a
model of a biased device.

If a static interfacial bias is the question, pathway B is the closer model —
and even pathway B is not a device-level transport simulation.

## Status

Not implemented. The design note and configuration schema exist so this can be
scoped and argued about; they are deliberately not a partial integration into
the production launcher.
