# X-q02-direct-3d14-rs30: direct sampling of star14_30 vs PR 52 (3D 14e rs 30)

Checkpoint 3 (research only, no PR). Checkpoint 2 text is kept below for the record. Prepared by an AI system (Grok Bot, Hubbard research line).

## Checkpoint 3 (2026-12-24): all star blocks cross-scored, star extended to 250 blocks

- cross_local scoring: all 250 star14_30 blocks (was 62 of 165) and 307 of 400 PR 52 blocks (was 74). The PR 52 subset is spread over the run by bit-reversed block order, so it is an unbiased subsample. PR 52 cross-scoring evaluates the star state and costs ~20 s per block; a box-wide out-of-memory kill stopped the two cross-scoring workers at 307 PR 52 blocks. Resume with `python cross_bank_locked.py pr52`.
- star14_30 direct chains extended from block 165 to block 250 (sampler stopped cleanly at its checkpoint).
- Two helpers: cross_bank.py (one bank only) and cross_bank_locked.py (one bank, with per-block lock files so two workers can share a bank). tail_checks.py: energies, start gaps, kinetic gaps and rank log|psi| R-hat from block 0, 20, 40, 80 and 165 (tail_checks.json).

### Direct energies (uHa/e)
| state | blocks | E | SE | split R-hat E | rank R-hat log\|psi\| | kinetic gap | uniform - compressed |
|---|---|---|---|---|---|---|---|
| star14_30 | 250 | -22980.08 | 5.60 | 1.005 | 1.011 | -178.7 +- 70.7 | +5.7 +- 11.5 |
| PR 52 | 400 | -22978.73 | 4.71 | 1.003 | 1.022 | +13.1 +- 60.3 | +3.2 +- 9.7 |

Direct gain of star14_30 over PR 52: +1.35 +- 7.32 (all blocks), +2.85 +- 7.16 (blocks >= 20), +2.26 +- 7.37 (>= 40), +1.48 +- 8.22 (>= 80). By start (all blocks): uniform +0.10 +- 11.11, compressed +2.60 +- 10.16.

Start gaps (uniform minus compressed): star +5.7 +- 11.5 (all), -2.6 +- 11.4 (>= 20), -8.6 +- 12.2 (>= 40), -21.8 +- 12.6 (>= 80; was -41.4 +- 11.9 at 165 blocks), and -2.3 +- 23.6 over the new blocks 165-249. The late reversal has shrunk toward zero but the tail is still negative. Star kinetic gap stays negative: -178.7 +- 70.7 (all), -176 +- 106 (>= 80), about 2.5 SE below zero; PR 52 +13.1 +- 60.3.

### Bidirectional reweighting (bidir_final_burnN.json, chain jackknife SE)
| blocks used | star bank (250 blocks) | PR 52 bank (307 blocks) | inverse-variance combination |
|---|---|---|---|
| all | +3.89 +- 2.35 | +2.48 +- 1.48 | **+2.88 +- 1.25** |
| >= 20 | +4.15 +- 2.24 | +2.02 +- 1.35 | +2.60 +- 1.16 |
| >= 40 | +4.92 +- 2.52 | +2.24 +- 1.46 | +2.91 +- 1.27 |
| >= 60 | +5.21 +- 2.65 | +1.23 +- 1.56 | +2.25 +- 1.35 |

ESS fractions 0.980 (star bank) and 0.983 (PR 52 bank); max weight / mean 4.64 and 2.26; direction difference +1.41 +- 2.77.
By start (all blocks): star bank uniform +3.73 +- 3.97, compressed +4.02 +- 2.79; PR 52 bank uniform +3.02 +- 1.60, compressed +1.92 +- 2.62. The earlier ~1.5 SE disagreement between start halves has gone away.
Kinetic balance on the reweighted data (eloc minus gradient estimator): star bank, sampled star -178.7, PR 52 reweighted -179.2; PR 52 bank, sampled PR 52 +7.2, star reweighted +4.0.

### Conclusion
The bidirectional reweighted gain of star14_30 over PR 52 is +2.88 +- 1.25 uHa/e (2.3 SE above zero), positive in both directions and in both start halves, and consistent with the direct difference +1.35 +- 7.32. However the star kinetic-balance gap is -179 +- 71 (about 2.5 SE below zero), the tail start gap (>= 80) is still -21.8 +- 12.6, and the blocks >= 60 reweighted gain is +2.25 +- 1.35 (1.7 SE). The success gate requires a passed kinetic-balance check, so the item stays open (positive but not cleanly resolved).

---

## Checkpoint 2 record

## Setup
- star14_30: research/heg-periodic-fields/shells/star14_30.npz with shells/state3.py.
- PR 52: modes/cycle-14_30.npz (sha256 daa3b64b..., identical to the PR 52 checkpoint at d3c82a7e) with modes/state.py.
- Evaluator: JAX float64 of the reference Python evaluators (star max |dlog| 3.0e-14, PR 52 2.2e-12 vs NumPy).
- Local energy: JAX gradient, central finite-difference Laplacian (h = 1e-4 bohr; no compiled Hessians), Ewald potential from the compiled base sampler.
- Sampler: all-electron random-walk Metropolis, step 0.05 rs units (1.5 bohr), acceptance ~0.67. 16 chains per state (even = uniform starts, odd = compressed starts within 0.14 L), 1000 warmup sweeps, blocks of 4 retained configs per chain, stride 5. ckpt_*.npz holds positions, logpsi, RNG state and counters.

## Direct energies (uHa/e)
| state | blocks | samples | E | SE | split R-hat E | rank R-hat log\|psi\| | kinetic gap | uniform - compressed |
|---|---|---|---|---|---|---|---|---|
| star14_30 | 165 | 10560 | -22984.53 | 7.93 | 1.008 | 1.015 | -127 +- 61 | +9.8 +- 16.2 |
| PR 52 | 400 | 25600 | -22978.73 | 4.71 | 1.003 | 1.022 | +13 +- 60 | +3.2 +- 9.7 |

Direct gain of star14_30 over PR 52 (difference of independent means): +5.80 +- 9.22 (all blocks); dropping the first 20 blocks +8.26 +- 8.62; dropping 40 blocks +8.80 +- 8.87. By start (all blocks): uniform +2.49 +- 13.69, compressed +9.10 +- 13.02.
Mixing: rank log|psi| R-hat is now below 1.05 for both states. The uniform-minus-compressed gap over all blocks is consistent with zero for both, but it changes sign along the run: star windows of 20 blocks give +100, +61, +75, +21, -64, -60, -20, -33 (blocks 0-160), and after dropping the first 80 star blocks the gap is -41.4 +- 11.9. Dropping the first 80 blocks also raises the star log|psi| R-hat to 1.055. So the start gap is a slow, wandering chain-group difference rather than a settled zero; treat the direct means with that caveat. No crowding (minimum nearest-neighbour distance 6.1 bohr star, 8.4 bohr PR 52).

## Bidirectional paired reweighting (bidir.py, chain jackknife SE)
On a bank sampled from |psi_A|^2, the weight to B is w = |psi_B/psi_A|^2 and E_B = sum w E_loc,B / sum w; the gain of star over PR 52 is E_PR52 - E_star.
cross_local.py computed the other state's local energy (FD Laplacian) on spread-out subsets of blocks (bit-reversed block order, both banks alternating): 62 of 165 star blocks (3968 samples) and 74 of 400 PR 52 blocks (4736 samples).

| blocks used | star bank: PR52 -> star weight | PR 52 bank: star -> PR52 weight | inverse-variance combination |
|---|---|---|---|
| all | +3.25 +- 4.06 | +3.99 +- 2.71 | **+3.76 +- 2.25** |
| block >= 20 | +2.81 +- 3.56 | +1.86 +- 2.34 | +2.15 +- 1.95 |
| block >= 40 | +5.34 +- 4.58 | +2.26 +- 2.43 | +2.94 +- 2.15 |
| block >= 60 | +4.73 +- 5.32 | +0.94 +- 2.63 | +1.68 +- 2.36 |

Diagnostics (all blocks): ESS fraction of the reweighted distribution 0.980 (star bank) and 0.983 (PR 52 bank); largest weight / mean weight 2.33 and 2.26; direction difference -0.74 +- 4.88.
By start (all blocks): star bank uniform +8.18 +- 6.42, compressed -2.14 +- 4.50; PR 52 bank uniform +8.17 +- 3.31, compressed -0.23 +- 3.95. The uniform-start half gives a larger gain in both directions, by roughly 1.5 SE.
Local-energy differences between the two states are heavy-tailed (a few configurations differ by 10^3 uHa/e, one by 6400; stable under FD steps 3e-4 to 3e-5, so not an FD artefact), which keeps the paired SE at ~2-4 instead of the hoped 0.5-1.5.

Kinetic balance on the reweighted subsets (eloc minus gradient estimator): star bank, sampled state -34, other state reweighted -20; PR 52 bank, -22 and -22 (uHa/e). Full-bank kinetic gaps: star -127 +- 61 (about 2 SE below zero), PR 52 +13 +- 60.

## Conclusion
The reweighted gain of star14_30 over PR 52 is positive, +3.8 +- 2.3 (all blocks) or +2.2 +- 2.0 (blocks >= 20), consistent with the earlier reweighted values +2.83 to +4.10, and the direct difference +5.8 +- 9.2 agrees within its error. It is not resolved beyond 2 SE, the two start halves disagree at ~1.5 SE, and the star kinetic gap is about 2 SE from zero, so the item stays open (inconclusive).

## Files
- run.py: checkpointed sampler. cross_local.py: other-state local energies. bidir.py / bidir_burn.py: bidirectional reweighting (bidir_burnN.json = blocks >= N).
- analyze.py, mix.py (mix_final.json), windows.py (windows20.txt), kbal.py (kbal.json), paired_start.py, corr.py, outl.py (FD-step check of outliers).
- blocks_*/, ckpt_*.npz: samples and sampler checkpoints (star stopped at block 165, PR 52 at 400).

Resume: python run.py star 0.05 1 16 <target> 4 5 1000 ; python cross_local.py ; python bidir.py
