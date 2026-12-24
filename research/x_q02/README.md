# X-q02-direct-3d14-rs30: direct sampling of star14_30 vs PR 52 (3D 14e rs 30)

Checkpoint 2 (research only, no PR). Prepared by an AI system (Grok Bot, Hubbard research line).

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
