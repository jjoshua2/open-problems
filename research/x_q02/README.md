# X-q02-direct-3d14-rs30: direct sampling of star14_30 vs PR 52 (3D 14e rs 30)

Final (research only, no PR). Checkpoints 3 and 2 are kept below for the record. Prepared by an AI system (Grok Bot, Hubbard research line).

## Final (2026-12-24): all 650 blocks cross-scored, kinetic-gap diagnosis. Verdict: mixed

- Cross-scoring finished: all 250 star14_30 blocks and all 400 PR 52 blocks now have the other state's local energy (cross_local/). The last PR 52 blocks were scored by one nice-19 worker; two box-wide out-of-memory kills caused by other processes stopped it on the way (per-block files stayed intact, resumed).
- Direct energies unchanged: star14_30 -22980.08 +- 5.60 (250 blocks), PR 52 -22978.73 +- 4.71 (400 blocks). Direct gain +1.35 +- 7.32 (all), +2.85 +- 7.16 (>= 20), +2.26 +- 7.37 (>= 40), +1.48 +- 8.22 (>= 80). By start: uniform +0.10 +- 11.11, compressed +2.60 +- 10.16.

### Bidirectional reweighting, all blocks (bidir_all_burnN.json, chain jackknife SE), gain of star14_30 over PR 52, uHa/e
| blocks used | star bank (250) | PR 52 bank (400) | inverse-variance combination |
|---|---|---|---|
| all | +3.89 +- 2.35 | +2.61 +- 1.49 | **+2.98 +- 1.26** (2.4 SE) |
| >= 20 | +4.15 +- 2.24 | +2.52 +- 1.45 | +3.00 +- 1.22 |
| >= 40 | +4.92 +- 2.52 | +2.62 +- 1.58 | +3.27 +- 1.34 |
| >= 60 | +5.21 +- 2.65 | +1.83 +- 1.63 | +2.76 +- 1.39 |

ESS fractions 0.980 (star bank) and 0.982 (PR 52 bank); max weight / mean 4.64 and 3.29; direction difference +1.28 +- 2.78.
By start (all blocks): star bank uniform +3.73 +- 3.97, compressed +4.02 +- 2.79; PR 52 bank uniform +3.39 +- 1.44, compressed +1.83 +- 2.71.

### Kinetic-gap diagnosis (kgap_*.py, kgap_*.json)
The kinetic gap is eloc minus the gradient estimator; eloc itself is well behaved (std 385 uHa/e, range -27387 to -17717 on the star bank), the whole tail is in the gradient estimator kgrad (star bank max +909583).

| gap series | n | mean +- bootstrap SE | median | IQR | 0.5% trimmed mean | mean without 10 most negative | min |
|---|---|---|---|---|---|---|---|
| star on star bank | 16000 | -178.7 +- 79 | +300.1 | [-1166, +1494] | -3.4 +- 31 | -43.4 | -927299 |
| PR 52 on star bank | 16000 | -1326 +- 639 | +315.6 | [-1149, +1508] | +4.0 +- 31 | -44.1 | -7271668 |
| PR 52 on PR 52 bank | 25600 | +13.1 +- 29 | +369.3 | [-1095, +1544] | +88.3 +- 23 | +47.4 | -369158 |
| star on PR 52 bank | 25600 | -324.9 +- 205 | +344.1 | [-1129, +1530] | +58.7 +- 24 | +4.4 | -4908896 |

- Heavy tail: on the star bank the single worst sample is 32% of the summed gap, the 10 worst 76%, the 50 worst 99%. Removing the 10 worst moves the mean from -178.7 to -43.4. The median is +300 and the trimmed means are consistent with zero.
- The negative gap belongs to the star BANK, not to the star state: on the star bank both states have negative gaps (star -178.7, PR 52 -1326 because of even larger spikes, down to -7.3e6), while on the PR 52 bank the PR 52 gap is +13.1 and the star state reweighted to its own distribution is +10.9 +- 28. The star bank simply drew more and deeper near-node spikes.
- Top-10 worst star14_30 configs (block / chain / slot):

| block/chain/slot | gap | eloc | kgrad | log\|psi\| | \|grad log\|psi\|\| | min NN (bohr) | NN pair | node distance along grad (bohr) | gap h/2 | gap h/4 | gap h/10 | gap from gradient differences |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 177 / 12 / 2 | -927299 | -17717 | 909583 | 5.04 | 5.12 | 23.7 | unlike | 0.2 | -927271 | -927180 | -926817 | -926280 |
| 220 / 15 / 2 | -525198 | -24424 | 500774 | 4.24 | 3.84 | 23.9 | like | 0.27 | -525175 | -525194 | -525583 | -525198 |
| 29 / 7 / 2 | -321827 | -26202 | 295625 | 5.46 | 3.00 | 32.4 | unlike | 0.34 | -321805 | -321723 | -321198 | -321624 |
| 188 / 4 / 1 | -110942 | -27387 | 83554 | 6.99 | 1.76 | 25.5 | unlike | 0.59 | -110933 | -110949 | -110929 | -110995 |
| 32 / 3 / 2 | -57761 | -20517 | 37244 | 1.32 | 1.29 | 19.8 | unlike | 0.86 | -57759 | -57776 | -57859 | -57637 |
| 145 / 3 / 1 | -51504 | -21786 | 29718 | 5.27 | 1.25 | 27.6 | unlike | 0.87 | -51500 | -51495 | -51450 | -51664 |
| 171 / 11 / 3 | -48153 | -21860 | 26294 | 7.70 | 1.22 | 33.3 | unlike | 0.85 | -48155 | -48162 | -48157 | -48151 |
| 80 / 8 / 0 | -44670 | -26514 | 18157 | 6.98 | 1.11 | 19.0 | unlike | 0.99 | -44673 | -44690 | -44818 | -44793 |
| 47 / 5 / 0 | -42080 | -25042 | 17038 | 5.76 | 1.10 | 27.0 | unlike | 1.07 | -42094 | -42127 | -42388 | -42166 |
| 197 / 6 / 2 | -35350 | -22586 | 12764 | 6.02 | 1.04 | 24.1 | like | 1.07 | -35317 | -35234 | -34500 | -35425 |

Top-10 worst PR 52 configs:

| block/chain/slot | gap | eloc | kgrad | log\|psi\| | \|grad log\|psi\|\| | min NN (bohr) | NN pair | node distance along grad (bohr) | gap h/2 | gap h/4 | gap h/10 | gap from gradient differences |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 274 / 0 / 1 | -369158 | -21798 | 347360 | 6.40 | 3.23 | 18.6 | unlike | 0.32 | -369144 | -369121 | -368905 | -369395 |
| 261 / 15 / 1 | -131054 | -28011 | 103042 | 3.48 | 1.88 | 16.7 | unlike | 0.56 | -131040 | -130959 | -130486 | -131033 |
| 142 / 5 / 0 | -78960 | -24667 | 54293 | 7.05 | 1.50 | 25.3 | like | 0.68 | -78959 | -78977 | -79037 | -78654 |
| 84 / 4 / 3 | -63675 | -23821 | 39854 | 4.66 | 1.34 | 25.1 | unlike | 0.77 | -63663 | -63629 | -63363 | -63779 |
| 113 / 9 / 0 | -53120 | -24384 | 28736 | 6.48 | 1.24 | 27.5 | like | 0.86 | -53117 | -53100 | -53044 | -53385 |
| 268 / 9 / 1 | -39397 | -24117 | 15280 | 5.54 | 1.07 | 26.8 | like | 1.02 | -39399 | -39391 | -39364 | -39286 |
| 298 / 12 / 3 | -37494 | -22674 | 14820 | 7.17 | 1.08 | 31.9 | unlike | 0.97 | -37504 | -37529 | -37680 | -37353 |
| 288 / 4 / 1 | -36869 | -22441 | 14429 | 6.67 | 1.07 | 29.9 | like | 1.02 | -36875 | -36892 | -37014 | -36637 |
| 288 / 4 / 0 | -35152 | -23446 | 11705 | 6.74 | 1.04 | 34.1 | like | 1.01 | -35159 | -35176 | -35333 | -35180 |
| 84 / 4 / 2 | -33437 | -22363 | 11074 | 4.33 | 0.99 | 24.8 | unlike | 1.13 | -33447 | -33468 | -33653 | -33459 |

(h = 1e-4 bohr is the production step. Median-gap control configs: |grad log|psi|| about 0.28, gap about +300, stable to within ~150 across steps.)

- Not a finite-difference artifact: re-evaluating the top-10 outliers with the reference NumPy evaluator at h, h/2, h/4, h/10 and h = 1e-3 changes the gap by at most ~2.5% (worst star config -927291 at h, -926817 at h/10), and a Laplacian from central differences of the gradient agrees. No FD stencil point crosses a node.
- Nodal proximity: the outliers are not close particle pairs (min NN 19-33 bohr, near the median 27.5). They sit 0.2-1.1 bohr from a node along the gradient direction, with |grad log|psi|| of 1.0-5.1 against ~0.28 for typical configs; median-gap configs found no node within 3 bohr along the scanned directions. The outliers are isolated single samples; neighbouring stored configs are normal.
- Tail frequency: configs with star gap < -1e5 occur at 0.25 +- 0.13 per 1000 samples on the star bank and 0.27 +- 0.10 per 1000 on the PR 52 bank (unweighted), so the star bank is not enriched in near-node configurations of the star state. Both banks use the same all-electron random-walk Metropolis sampler; acceptance 0.6713 (star) vs 0.6711 (PR 52); repeated stored configs 0.46% vs 0.33%. Low-log|psi| occupancy is the same (log|psi| < 5: 0.875% vs 0.902%). No sign of the frozen-near-node sampling error of Q-05.
- Conclusion on the gap: heavy-tailed variance of the gradient estimator near nodes, not an FD artifact and not a detected sampling bias. Robust versions of the star kinetic gap are consistent with zero (0.5% trimmed -3 +- 31), and the star gap estimated from the PR 52 bank by reweighting is +10.9 +- 28. The raw -178.7 +- 71 (-2.5 SE) overstates the evidence against kinetic balance.

### Verdict
mixed. The bidirectional reweighted gain of star14_30 over PR 52 is +2.98 +- 1.26 uHa/e (2.4 SE), positive in both directions, all burn-ins and both starts, and the kinetic-gap objection is explained as heavy-tail variance. But the direct difference +1.35 +- 7.32 is unresolved, the star tail start gap (blocks >= 80) is -21.8 +- 12.6 (1.7 SE), and the >= 60 reweighted gain is +2.76 +- 1.39 (2.0 SE). star14_30 is probably lower than PR 52 by about 3 uHa/e, but the direct gate is not met.

---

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
