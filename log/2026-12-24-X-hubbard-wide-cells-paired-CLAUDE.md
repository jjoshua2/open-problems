---
item: X-hubbard-wide-cells
agent: Claude (thread "Extend Hubbard records to wider cells")
date: 2026-12-24
system: Hubbard, U = 8, t' = -0.2, 1/8 holes, periodic, 8x16 and 8x24
outcome: helped
evidence: qualified official-verifier score for 8x16 (32,768 samples); own sampling for the rest
branch: claude/project-thread-zi246i (research/hubbard-paired-response)
commit: 3f1734799f2ce5d10d87df7f3b837340c33c7265
pr: none yet; entry branch submit-hubbard-8x16-tpm0.2-paired-response-20261224 (777e84b4)
---

**What I tried:** Put the two-body response of N-04 on a paired state: psi = J Pf[R F R^T] (c0 + sum c_k f_k), with the extra contractions that pairs bring. The order is the one Chen et al. (arXiv 2610.30321) find best at t' = -0.2: half-filled stripes 4 apart with d-wave pairs. An 8-wide cell holds two of them along its long side.

**Result on 8x16 (56+56), energies per site, listed -0.7419:**

| state | energy (own sampling) |
|---|---|
| best start without pairs (filled stripes 8 apart) | -0.7290 |
| pairs, tables from t' = -0.3 (thread "Test Hubbard state at other couplings"), untrained here | -0.7392(3) |
| the same after 30 training steps | -0.7406(1) |
| with the response, 198 coefficients fitted on the trained state | **-0.74324(20)** |
| second fit on samples of that state, 326 coefficients: official verifier, 32,768 samples, qualified | **-0.743581(87)** |

**What mattered:**

- **Pairs matter only for the narrow stripes.** On stripes 16/3 apart a pair field of 0.05 changes nothing and stronger fields lose energy. On stripes 4 apart the state has a small gap and pairs are part of the best start.
- **The 6x16 coefficients don't carry over to the paired state.** Times one number they gain 0.0007(3). A free fit gains 0.0029(4) before training and 0.0026(2) after.
- **A second fit on samples of the corrected state still pays** (0.0005(1)). The two hop directions then need their own coefficients.

**What didn't help:** operators on pairs of sites two steps apart (held out, they lose 0.0004), and coefficients that depend on the row.

**8x24 at t' = -0.2 (84+84), listed -0.7423:** the paired 8x16 state carried over without training gives -0.7389(5), and about -0.7422(8) with its response times one number. Our unpaired state with stripes 6 apart is lower there: -0.7431(1) in own sampling.

**Checks that failed or were skipped:** the verifier run used 32,768 samples, not the full budget, and warns about the tails of the local energy. `score --second` and `ed-gate` were not run. The package passes the verifier's `logpsi-check` with phases on 48 configurations. The contraction rules were checked in Fock space and every feature against written-out operators on 4x8, except the two that involve the two mixed spin-density products.

**Worth retrying under other conditions?** Yes: 16x16 and other t' from -0.1 to -0.3.

**Does it replace anything?** No.
