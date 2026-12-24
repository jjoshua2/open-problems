---
item: X-q02-direct-3d14-rs30
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: 3D simple cubic, 14 electrons, rs 30
outcome: mixed
evidence: own sampling
branch: hubbard-x-q02-direct-3d14-rs30-20261224
commit: faa36e9dc401e5aaf09c50c06bb219fefc164c3e
pr: none
---

**What I tried:** Direct MCMC of shells/star14_30.npz against the PR 52 weights (modes/cycle-14_30.npz, sha256 daa3b64b...). JAX float64 evaluators of the reference Python states agree with NumPy to 3e-14 (star) and 2e-12 (PR 52). Local energy uses the JAX gradient, a central finite-difference Laplacian (h = 1e-4 bohr) and the Ewald potential from the compiled base sampler, which matches the verifier Ewald to 4e-8 Ha. All-electron random-walk Metropolis, step 0.05 rs units (1.5 bohr), acceptance about 0.67. 16 chains per state, half uniform starts and half compressed starts (0.14 L), 1000 warmup sweeps, stride 5.

**Result (interim, uHa/e):**
- star14_30: -22982.79 ± 18.44 (54 blocks, 3456 samples). Energy split R-hat 1.018, rank-normalised log|psi| R-hat 1.130.
- PR 52: -22974.93 ± 12.96 (110 blocks, 7040 samples). Energy split R-hat 1.010, rank-normalised log|psi| R-hat 1.064.
- Direct gain of star14_30 over PR 52: +7.85 ± 22.54. By start: uniform -10.6 ± 28.6, compressed +26.3 ± 26.9.
- The reweighted estimates quoted for this state were +2.83 to +4.10; the direct result neither confirms nor rules them out.

**Checks:**
- Kinetic balance (local energy minus gradient estimator): star -137 ± 208, PR 52 +27 ± 98. Both consistent with zero, but loose.
- Start dependence: uniform minus compressed start energy is +82.6 ± 31.2 for star and +45.7 ± 23.9 for PR 52. The star gap fell from 98 to 67 between halves. Together with log|psi| R-hat above 1.05, the chains are not fully mixed, so the start split is a warning rather than a measured bias.
- No crowding: smallest nearest-neighbour distance 6.1 bohr (star) and 9.5 bohr (PR 52).
- PR 52 direct energy agrees with the entry (-22986.50 ± 8.47) and with the Q-04 full check (-22976.27 ± 1.28).

**Not done:** paired reweighting cross-check, longer chains to bring log|psi| R-hat below 1.05, verifier run. The star run was still going when this checkpoint was committed; its later blocks are not in commit 8ad0e4a0.

**Retry:** yes. Resume from the checkpoints, extend both states, and add the reweighted comparison.

## Checkpoint 2 (2026-12-24, commit ccf6a09a)

**What I tried:** Continued both direct chains from their checkpoints (star14_30 to 165 blocks, PR 52 to 400 blocks) and added bidirectional paired reweighting. cross_local.py evaluates the other state's local energy (finite-difference Laplacian, no compiled Hessians) on spread-out subsets of blocks: 62 of 165 star blocks (3968 samples) and 74 of 400 PR 52 blocks (4736 samples). Both samplers were stopped cleanly at checkpoints; a box-wide out-of-memory kill earlier in the session stopped them once, and they resumed from checkpoints without losing blocks.

**Direct energies (uHa/e):**
- star14_30: -22984.53 ± 7.93 (165 blocks, 10560 samples). Energy split R-hat 1.008, rank log|psi| R-hat 1.015.
- PR 52: -22978.73 ± 4.71 (400 blocks, 25600 samples). Energy split R-hat 1.003, rank log|psi| R-hat 1.022.
- Direct gain of star14_30 over PR 52: +5.80 ± 9.22 (all blocks), +8.26 ± 8.62 after dropping 20 blocks, +8.80 ± 8.87 after dropping 40. By start: uniform +2.49 ± 13.69, compressed +9.10 ± 13.02.

**Bidirectional reweighting, gain of star14_30 over PR 52 (uHa/e, chain jackknife):**
- All covered blocks: star bank (reweighted to PR 52) +3.25 ± 4.06; PR 52 bank (reweighted to star) +3.99 ± 2.71; inverse-variance combination **+3.76 ± 2.25**. ESS fractions 0.980 and 0.983; max weight / mean 2.33 and 2.26; direction difference -0.74 ± 4.88.
- Blocks >= 20: +2.81 ± 3.56 and +1.86 ± 2.34; combined +2.15 ± 1.95.
- Blocks >= 40: +5.34 ± 4.58 and +2.26 ± 2.43; combined +2.94 ± 2.15.
- Blocks >= 60: +4.73 ± 5.32 and +0.94 ± 2.63; combined +1.68 ± 2.36.
- By start (all blocks): star bank uniform +8.18 ± 6.42, compressed -2.14 ± 4.50; PR 52 bank uniform +8.17 ± 3.31, compressed -0.23 ± 3.95.
- The paired SE is 2-4 rather than 0.5-1.5 because the local-energy difference between the states is heavy-tailed (occasional differences of order 10^3 uHa/e; the largest, 6400, is stable for FD steps 3e-4 to 3e-5).

**Checks:**
- Start dependence, uniform minus compressed: star +9.8 ± 16.2 over all blocks (was +82.6 ± 31.2), PR 52 +3.2 ± 9.7 (was +45.7 ± 23.9). But the star gap changes sign along the run (20-block windows +100, +61, +75, +21, -64, -60, -20, -33), and after dropping the first 80 star blocks it is -41.4 ± 11.9 while the log|psi| R-hat of that tail is 1.055. So this is a slow wandering difference between chain groups, not a settled zero.
- Kinetic balance (eloc minus gradient estimator): full banks star -127 ± 61 (about 2 SE below zero), PR 52 +13 ± 60. On the reweighted subsets: star bank -34 (sampled state) and -20 (other state, reweighted); PR 52 bank -22 and -22.
- No crowding: minimum nearest-neighbour distance 6.1 bohr (star), 8.4 bohr (PR 52).

**Outcome:** inconclusive, status stays open. The reweighted gain is positive and consistent with the earlier +2.83 to +4.10, and the direct difference agrees within its large error, but it is below 2 SE, the start halves of the reweighted gain differ by about 1.5 SE, and the star kinetic gap is about 2 SE from zero.

**Retry:** yes. Finish cross_local.py on all blocks (about 16 s per block), and extend star14_30 further to see whether the late start-gap reversal persists.

## Checkpoint 3 (2026-12-24, commit 0105ad89)

**What I tried:** Cross-scored the other state's local energy (finite-difference Laplacian, no compiled Hessians) on all 250 star14_30 blocks (was 62 of 165) and on 307 of 400 PR 52 blocks (was 74; spread over the run by bit-reversed order, so an unbiased subsample). Extended the star14_30 direct chains from block 165 to block 250. A box-wide out-of-memory kill stopped the cross-scoring workers at 307 PR 52 blocks; completed per-block files are intact.

**Direct energies (uHa/e):**
- star14_30: -22980.08 ± 5.60 (250 blocks). Split R-hat E 1.005, rank log|psi| R-hat 1.011.
- PR 52: -22978.73 ± 4.71 (400 blocks). Split R-hat E 1.003, rank log|psi| R-hat 1.022.
- Direct gain of star14_30 over PR 52: +1.35 ± 7.32 (all blocks), +2.85 ± 7.16 (>= 20), +2.26 ± 7.37 (>= 40), +1.48 ± 8.22 (>= 80). By start: uniform +0.10 ± 11.11, compressed +2.60 ± 10.16.

**Bidirectional reweighting, gain of star14_30 over PR 52 (uHa/e, chain jackknife):**
- All covered blocks: star bank +3.89 ± 2.35, PR 52 bank +2.48 ± 1.48, combination **+2.88 ± 1.25** (2.3 SE above zero). ESS fractions 0.980 / 0.983; max weight / mean 4.64 / 2.26; direction difference +1.41 ± 2.77.
- Blocks >= 20: +4.15 ± 2.24 and +2.02 ± 1.35; combined +2.60 ± 1.16.
- Blocks >= 40: +4.92 ± 2.52 and +2.24 ± 1.46; combined +2.91 ± 1.27.
- Blocks >= 60: +5.21 ± 2.65 and +1.23 ± 1.56; combined +2.25 ± 1.35.
- By start (all blocks): star bank uniform +3.73 ± 3.97, compressed +4.02 ± 2.79; PR 52 bank uniform +3.02 ± 1.60, compressed +1.92 ± 2.62. The earlier start-half disagreement is gone.

**Checks:**
- Start gap (uniform minus compressed), star: +5.7 ± 11.5 (all), -21.8 ± 12.6 (blocks >= 80; was -41.4 ± 11.9), -2.3 ± 23.6 over new blocks 165-249. The late reversal shrank but the tail is still negative. PR 52: +3.2 ± 9.7 (all).
- Kinetic balance (eloc minus gradient estimator): star -178.7 ± 70.7 over all 250 blocks (about 2.5 SE below zero; was -127 ± 61), PR 52 +13.1 ± 60.3. On the reweighted data: star bank -178.7 (sampled) / -179.2 (PR 52 reweighted); PR 52 bank +7.2 / +4.0.

**Outcome:** inconclusive, status stays open. The reweighted gain is now 2.3 SE above zero and consistent across directions and starts, but the success gate also needs a passed kinetic-balance check, and the star kinetic gap is about 2.5 SE below zero; the tail start gap is still negative and the blocks >= 60 reweighted gain is 1.7 SE.

**Retry:** yes. Understand the negative star kinetic gap (possible heavy-tailed local energies), finish cross-scoring the remaining 93 PR 52 blocks, and extend star chains further to settle the tail start gap.

## Final (2026-12-24, commit faa36e9d)

**What I tried:** Finished cross-scoring the other state's local energy on the remaining 93 PR 52 blocks, so all 250 star14_30 blocks and all 400 PR 52 blocks are cross-scored (one nice-19 worker; two box-wide out-of-memory kills caused by other processes interrupted it, per-block files stayed intact and it was resumed). Then diagnosed the negative star14_30 kinetic gap (eloc minus the gradient estimator).

**Direct energies (uHa/e):** star14_30 -22980.08 ± 5.60 (250 blocks), PR 52 -22978.73 ± 4.71 (400 blocks). Direct gain of star14_30 over PR 52: +1.35 ± 7.32 (all), +2.85 ± 7.16 (>= 20), +2.26 ± 7.37 (>= 40), +1.48 ± 8.22 (>= 80). By start: uniform +0.10 ± 11.11, compressed +2.60 ± 10.16.

**Bidirectional reweighting, all blocks (chain jackknife):**
- All: star bank +3.89 ± 2.35, PR 52 bank +2.61 ± 1.49, combination **+2.98 ± 1.26** (2.4 SE). ESS fractions 0.980 / 0.982; max weight / mean 4.64 / 3.29; direction difference +1.28 ± 2.78.
- Blocks >= 20: +3.00 ± 1.22; >= 40: +3.27 ± 1.34; >= 60: +2.76 ± 1.39.
- By start (all blocks): star bank uniform +3.73 ± 3.97, compressed +4.02 ± 2.79; PR 52 bank uniform +3.39 ± 1.44, compressed +1.83 ± 2.71.

**Kinetic-gap diagnosis:**
- The tail is entirely in the gradient estimator (kgrad up to +909583 on the star bank); eloc is well behaved (std 385). Star gap on its own bank: mean -178.7 ± 79 (block bootstrap), median +300.1, IQR [-1166, +1494], 0.5% trimmed mean -3.4 ± 31, mean without the 10 most negative samples -43.4. The single worst sample is 32% of the summed gap, the 10 worst 76%, the 50 worst 99%.
- The negative mean belongs to the star bank, not the star state: on the star bank the PR 52 state's own gap is -1326 ± 639 (spikes to -7.3e6), while on the PR 52 bank the PR 52 gap is +13.1 ± 29 and the star state reweighted to its own distribution has gap +10.9 ± 28. Unweighted, the star gap on the PR 52 bank is -324.9 ± 205 because that bank also contains near-node spikes of the star state (to -4.9e6) that carry tiny reweighting weights.
- Top-10 worst star configs have gaps from -927299 to -35350, log|psi| 1.3-7.7, |grad log|psi|| 1.04-5.12 (typical ~0.28), min NN 19-33 bohr (median 27.5), and sit 0.2-1.1 bohr from a node along the gradient direction. They are isolated single samples, not close particle pairs.
- Not a finite-difference artifact: recomputing the top-10 outliers with the reference NumPy evaluator at h, h/2, h/4, h/10 (h = 1e-4) and with a Laplacian from differences of the gradient changes each gap by at most ~2.5%; no stencil point crosses a node.
- No detected sampling bias: star-gap < -1e5 configs occur at 0.25 ± 0.13 per 1000 samples on the star bank and 0.27 ± 0.10 per 1000 on the PR 52 bank. Both banks use the same all-electron Metropolis sampler, acceptance 0.6713 vs 0.6711, log|psi| < 5 occupancy 0.875% vs 0.902%. Unlike Q-05, there is no frozen-near-node move here.
- Conclusion: the -178.7 ± 70.7 star kinetic gap is heavy-tailed variance of the gradient estimator near nodes. Robust and reweighted estimates are consistent with zero, so kinetic balance is not shown to fail.

**Outcome:** mixed, status done. The reweighted gain +2.98 ± 1.26 uHa/e is 2.4 SE above zero, positive in both directions, all burn-ins and both starts, and the kinetic-gap objection is explained as heavy-tail variance. But the direct difference +1.35 ± 7.32 is unresolved and the star tail start gap (blocks >= 80) is still -21.8 ± 12.6 (1.7 SE), so the direct success gate is not fully met.

**Retry:** optional. Longer star14_30 chains would tighten the tail start gap; a kinetic-balance check based on trimmed or reweighted gaps would avoid the heavy-tail problem.
