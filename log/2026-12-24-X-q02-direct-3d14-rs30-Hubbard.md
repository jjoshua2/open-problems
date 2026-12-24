---
item: X-q02-direct-3d14-rs30
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: 3D simple cubic, 14 electrons, rs 30
outcome: inconclusive
evidence: own sampling
branch: hubbard-x-q02-direct-3d14-rs30-20261224
commit: 8ad0e4a0203c020daad9270850f9e214edd70bba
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
