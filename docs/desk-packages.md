# Using NAMD Launcher from a calculation package

A *package* here is a self-contained folder that is approved, copied to the
cluster and run as a set of batch tasks: for example one NAMD window per AIMD
block, each with its own `namd_campaign.yaml`. Such packages used to carry
their own copies of small helper scripts (`slice_window.py`, `scf_summary.py`,
`render_campaign.py`, `setup_hfnamd.sh`, `setup_env.sh`). Those copies drift.
The same logic now lives here, tested, and a package only **pins a NAMD
Launcher commit or tag** and calls `inamd`.

| was (per-package copy) | now |
|---|---|
| `python3 slice_window.py SRC OUT --first F --last L [--sha256 H]` | `inamd window slice SRC OUT --first F --last L [--sha256 H]` |
| slice into a temp file just to hash it (`read_pins.sh`) | `inamd window slice SRC --first F --last L` (no `OUT`: hash only) |
| `sed -n 6,7p` + `grep -c configuration` + `sha256sum` | `inamd window info SRC` |
| `python3 scf_summary.py SNAP --first F --last L --vbm V --out J` | `inamd scf summary SNAP --first F --last L --vbm V --out J` |
| `python3 render_campaign.py W OUT [--four-band]` | `inamd render campaign W OUT --config T.json --template C.yaml [--four-band]` |
| `python3 render_campaign.py --get W KEY` | `inamd render get W KEY --config T.json` |
| `bash setup_hfnamd.sh existing BIN "MODULES" "LAUNCH"` | `inamd hfnamd record BIN --modules "MODULES" --launch "LAUNCH" --home .` |
| `bash setup_hfnamd.sh build "MODULES" "LAUNCH"` | `inamd hfnamd build --modules "MODULES" --launch "LAUNCH" --home .` |
| version/commit block at the end of `setup_env.sh` | `inamd env record --home . --repo tools/NAMD_Launcher` |
| `frame_done` / partial-move loop in the job script's `scf_range` | `inamd scf pending SNAP --first F --last L --move-partial --list` |
| `ln -f` of INCAR/KPOINTS/POTCAR into every frame | `inamd scf hardlink SNAP` |
| inline NELECT / VBM-occupied / CBM-empty assertions per chunk | `inamd check scf --snapshots SNAP --first F --last L --vbm V --nelect N` |
| `check_ok` (PASS or sha256 in `ACCEPTED_CHECKS.tsv`) | `inamd check accepted NAME REPORT --accepted ACCEPTED_CHECKS.tsv` |
| inline INICON assertions before hfnamd | `inamd check inicon` (defaults from the campaign) |
| step 9 WAVECAR removal | `inamd wavecars remove --accepted ACCEPTED_CHECKS.tsv [--execute]` |
| step 10 four-band combine from caches | `inamd nac rewindow --from SOURCE`, CA-NAC, then `inamd nac rewindow --verify` |
| `task = 10 x window + step` arithmetic | `inamd tasks map --windows K --block 10 --extra E --task T` |
| pooling τ by hand | `inamd pool W1 W2 ... --out pooled.json` |

Outputs are the same files with the same content: a slice, the SCF summary
JSON and a rendered campaign are byte-identical to what the scripts wrote, so a
`window_sha256` recorded earlier is reproduced. `tools/HFNAMD_OK` keeps its
`binary / sha256 / mode / modules / launch / checked` lines, so a job script
that reads it with `awk '$1 == "sha256"'` is unchanged. All of them refuse to
overwrite an existing output; errors go to stderr as `ERROR: ...` with exit 2.

These commands need Python ≥ 3.10 with NAMD Launcher installed, so call them
through the package's environment (`"$env/bin/inamd"`, or `inamd` after
`conda activate`), not the cluster's system `python3`.

Gates exit 0 on PASS (or ACCEPTED) and 3 otherwise, so a job script can
write `inamd check accepted nac nac/check_nac.json --accepted ACCEPTED_CHECKS.tsv || exit 1`.
Mutating commands (`scf pending --move-partial`, `scf hardlink`,
`wavecars remove --execute`, `nac rewindow`) never overwrite or delete
anything except, for `wavecars remove --execute`, the WAVECARs it logs first.

## A resumable SCF chunk

```bash
inamd scf hardlink "$snap"                      # once, after `inamd snapshots prepare`
for d in $(inamd scf pending "$snap" --first 1 --last 100 --move-partial --list); do
  (cd "$d" && srun --kill-on-bad-exit=1 -n "$SLURM_NTASKS" vasp_gam > vasp.out 2>&1) || exit 1
done
inamd check scf --snapshots "$snap" --first 1 --last 100 --vbm "$vbm" --nelect "$nelect" \
  --summary-out scf_summary_001_100.json --out SCF_CHECK_001_100.json
```

## Bootstrap a package keeps

Installing NAMD Launcher necessarily happens before `inamd` exists, so a
package keeps a short setup step of its own. The essential part:

```bash
set -euo pipefail
export PYTHONNOUSERSITE=1
source "$CONDA_SH"
[ -d "$ENV" ] || conda create -y -p "$ENV" -c conda-forge --override-channels \
    python=3.11 numpy scipy matplotlib ase pyyaml pip
conda activate "$ENV"
nl=tools/NAMD_Launcher
[ -d "$nl" ] || { git clone --quiet "$REPO" "$nl"; git -C "$nl" checkout --quiet "$PIN"
                  "$ENV/bin/python" -s -m pip install --quiet --no-deps -e "$nl"; }
[ -z "$(git -C "$nl" status --porcelain --untracked-files=no)" ] || { echo "ERROR: $nl has local changes" >&2; exit 1; }
case "$(git -C "$nl" rev-parse HEAD)" in "$PIN"*) ;; *) echo "ERROR: $nl is not at $PIN" >&2; exit 1 ;; esac
[ -d "$nl/third_party/_src/CA-NAC" ] || bash "$nl/third_party/fetch.sh"
inamd env record --home . --repo "$nl"
```

`inamd env record` writes `tools/ENV_OK`: Python, numpy, scipy, ase and PyYAML
versions, the NAMD Launcher commit, the commit of each fetched engine
(CA-NAC, VaspBandUnfolding, Hefei-NAMD-DEV, Hefei-NAMD) and a check that
`CAnac` and `vaspwfc` import. An existing `ENV_OK` is kept as `ENV_OK.<UTC>`.

## The window table

`inamd render` reads a JSON object with a `windows` list. Each entry needs:

| key | meaning |
|---|---|
| `id`, `system`, `window` | names (`@ID@`, `@SYSTEM@`, `@WINDOW@`) |
| `times_ps` | `[t0, t1]` of the window (`@T0@`, `@T1@`, three decimals) |
| `nelect`, `vbm`, `cbm` | electrons and band edges (`@NELECT@`, `@VBM@`, `@CBM@`) |
| `bmin`, `bmax` | NAMD band window (`@BMIN@`, `@BMAX@`) |
| `bmin_stored`, `bmax_stored` | NAC bands stored (`@BMIN_STORED@`, `@BMAX_STORED@`) |
| `inicon_seed` | INICON seed (`@SEED@`) |

Other keys are allowed (source paths, sha256 values, frame ranges) and can be
read back with `inamd render get`. A window is refused unless its bands are
VBM, CBM = VBM+1, CBM+1 with VBM = NELECT/2 strictly inside the stored range;
`--four-band` sets BMIN = VBM−1 for a sensitivity run with the same seed. Any
`@NAME@` left in the output is refused.

## Pinning

Pin a tag (`v0.2.0`, …) or a full commit, and record it in the package. A pin
that is an ancestor of `main` keeps resolving; branches are never rewritten.
