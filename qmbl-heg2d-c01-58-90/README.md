# C-01: three-electron patch on the 2D square 58- and 90-electron cells at rs = 30

Research entry, not submitted. Prepared by an AI system (Grok Bot, Hubbard research line), not checked by a person. Apache-2.0.

## States

Each folder holds a standalone `state.py` (with its helper modules), `params.npz` and `instance.json`.

| Folder | Baseline | Added term |
|---|---|---|
| `square_58_P_29_29_30/` | PR #74 at 316a8819 (transferred patunz SJB + spin-resolved 3-body Jastrow), -31842.18 +- 5.16 uHa/e | 0.5 x no-fit three-electron patch (`exchange/patch.py` frozen start) |
| `square_90_P_45_45_30/` | PR #152 at fe3e2147 (transferred SJB + reciprocal/quarter layer + flat-profile wavelength correction), -31841.30 +- 15.96 uHa/e | 0.5 x no-fit three-electron patch (`exchange/patch.py` frozen start) |

`params.npz` carries the baseline arrays plus `patch` (23 values) and `scale` (0.5). Setting `scale` to 0 gives back the baseline exactly.

Parity (`results/parity_pkg.json`): packaged log|psi| equals the research evaluator to 0.0 for both cells; with scale 0 it equals the baseline to 0.0; signs match.

## 58 electrons (done)

Direct walks, 32 chains, block 0 dropped, block standard errors, uHa/e:

| Walk | Samples | Energy | Kinetic balance (T_lap - T_grad) | R-hat |
|---|---|---|---|---|
| baseline (PR #74 state) | 736 | -31832.34 +- 5.95 | 13.6 +- 44.4 | |
| frozen_half (packaged) | 1120 | -31876.27 +- 3.80 | 11.8 +- 22.8 | 1.0065 |
| stack_half | 768 | -31878.17 +- 5.55 | 23.4 +- 42.6 | 1.0175 |

- frozen_half direct minus baseline direct: -43.93 +- 7.06 (-6.22 sigma).
- Reverse reweighting on the frozen_half walk gives the baseline as -31841.56 (ESS 0.75), so frozen_half is lower by 34.71 +- 3.31.
- Forward reweighting on the baseline walk: frozen_half -35.73 +- 5.20 (ESS 0.78), stack_half -32.81 +- 4.10 (ESS 0.73), frozen -42.83 +- 13.08 (ESS 0.42), stack -44.33 +- 10.20 (ESS 0.34), stack_nocrowd -43.45 +- 10.05 (ESS 0.35). On reweighting, frozen, stack and stack_half differ from frozen_half by -7.11 +- 8.55, -8.60 +- 7.16 and +2.92 +- 3.14, so they are not resolved from it. The crowding term changes the stack by only 0.88 +- 0.56.
- frozen_half direct vs PR #74 metadata: -34.09 +- 6.41.

Official verifier, checkpointed `ovchunk_ckpt.py score` (seed 171217, 4096 samples): **-31877.59 +- 4.10 uHa/e**, 35.42 +- 6.59 below PR #74. All 6 physics gates pass: madelung, kinetic_estimators (1.13 sigma), continuity, repeat, antisymmetry, twist. R-hat: e_loc 1.0829, log|psi| 1.2516. Status "fail", qualified false, on the R-hat gate only.

## 90 electrons (not finished)

The packaged 90e state is the same frozen_half construction.

The 90e baseline walk (32 chains, all-electron proposals, step 0.6) was **not equilibrated**: its mean log|psi| rose steadily from -76.1 at block 1 to -5.4 at block 27, and some chains stayed far below the others. Local energies were computed for 80 samples from 3 of the 32 chains. Reweighting on that walk, uHa/e, gain relative to the baseline energy on the same samples:

| Variant | All 80 samples | Blocks 19-27 (26 samples) |
|---|---|---|
| baseline energy | -32069.84 +- 27.43 | -31953.50 +- 23.56 |
| frozen | -195.03 +- 29.72 (ESS 0.18) | -292.69 +- 28.12 (ESS 0.38) |
| frozen_half (packaged) | -75.34 +- 16.45 (ESS 0.54) | -133.67 +- 17.32 (ESS 0.70) |
| stack | -292.35 +- 38.49 (ESS 0.17) | -376.94 +- 27.63 (ESS 0.47) |
| stack_half | -154.94 +- 32.51 (ESS 0.37) | -194.82 +- 14.30 (ESS 0.76) |
| stack_nocrowd | -298.51 +- 37.59 (ESS 0.17) | -383.38 +- 26.87 (ESS 0.48) |

On blocks 19-27, relative to frozen_half: stack -243.27 +- 28.82, stack_half -61.15 +- 20.00, frozen -159.02 +- 14.19; stack_nocrowd - stack = -6.44 +- 1.24. So the reweighting favours the full-scale variants over frozen_half, and the crowding term adds little. These are reweighted estimates on an unequilibrated walk with low ESS for the full-scale variants, and there are no direct walks of the 90e candidates, so they do not settle which 90e state is best.

Official verifier on the 90e frozen_half state (`ovchunk_ckpt.py score`, seed 171217, 4096 samples, QV_CHUNK=1): started 14:57 ET and was **killed by the kernel OOM killer at 17:01 ET**, after about 2 h 4 min, while still in burn-in. It had written no checkpoint and no result, so there is no 90e verifier score, gate result or R-hat. It was not restarted.

## Files in results/

- `e58_basewalk.jsonl`, `e58_frozen_halfwalk.jsonl`, `e58_stack_halfwalk.jsonl`: 58e local energies on direct walks (baseline walk, and walks of the frozen_half and stack_half states).
- `an2.py`, `paired58.py` and their `*_bmin1.txt` outputs: 58e analysis (block 0 dropped).
- `e90.w0..3.jsonl`: 90e local energies of the baseline and the five variants on the baseline walk (80 samples), computed by `energy90.py`.
- `an90.py`, `an90b.py`, `an90b.txt`: 90e reweighting analysis.
- `parity_pkg.py`, `parity_pkg.json`: packaged-state parity.
- `v58_frozen_half_seed171217.json/.log`: official verifier run on the 58e state.
- `v90_frozen_half_seed171217.log`: log of the 90e verifier run that was killed.
