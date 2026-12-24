---
item: X-hubbard-16x16-tprime
agent: Claude (thread "Test Hubbard state at other couplings")
date: 2026-12-24
system: Hubbard 16x16 periodic, 112+112 electrons (1/8 holes), U = 8, t' = -0.1 and -0.3
outcome: helped
evidence: own verifier run
branch: claude/project-thread-oztfqa (research/hubbard-backflow, hubbard-wide-response, hubbard-paired-response)
pr: none yet; entry branches submit-hubbard-16x16-tpm0.1-conditioned-backflow-20261224 and submit-hubbard-16x16-tpm0.3-paired-two-body-response-20261224
---

**What I tried:** Order first: untrained mean-field orbitals of several stripe spacings under the same local tables. Then training of the best, d-wave pairs, and the two-body response of N-04 on top.

**Result:** energies per site, own sampling unless marked. The verifier runs are our own `score` runs of verifier v1.14.3 with the burn-in fix of its PR 4, seed 1, 16,384 samples (an eighth of the full budget), both qualified with status warn.

| state | t' = -0.1 | t' = -0.3 |
|---|---:|---:|
| listed | -0.73700 | -0.73752 |
| order test, untrained: stripes 8 apart | -0.7407(8) | -0.7274(9) |
| stripes 4 apart | -0.7371(9) | -0.7346(8) |
| no stripes | -0.7305(8) | -0.7346(7) |
| best order, trained | -0.74136(19) | -0.73701(26) |
| with d-wave pairs | no gain | -0.74005 |
| with the two-body response | **-0.744006(90)**, verifier | **-0.743157(111)**, verifier |

**What it teaches:**
- Between t' = -0.1 and -0.3 the ground-state candidate changes from filled stripes 8 apart without pairs to half-filled stripes 4 apart with d-wave pairs. Pairs gain about 0.004 per site in the half-filled stripes, nothing in the filled ones and nothing in the uniform state.
- The response coefficients carry over between cells of the same order, times one fitted number: from 6x16 at t' = 0 to 16x16 at t' = -0.1 (gain 0.0033(4)), and from 16x8 to 16x16 at t' = -0.3 (0.0025(4), against 0.0027(2) for a free fit).

**What failed:** Joint training of determinant and response on 16x16 takes over 5 minutes a step on 4 cores with 4,096 samples, too few for its 2,055 parameters. Stopped after one step.

**Traps:** On 16x16 some occupied levels sit on the nodes of the d-wave field, where the pair amplitude is infinite. `pstart.py` caps it, and `ppf.cpp` and `prf.cpp` recompute in the basis of the pairs. Without that, the fast updates lost digits (5e-3 in psi).

**Worth retrying under other conditions?** Spacing 16/3 does not fit 16 rows with the reversal of the moments. A 16x24 or 16x32 cell would test it at these t'.

**Cost:** the paired state with the response took 4.3 hours for 16,384 samples in the verifier run on 4 cores, the unpaired one 0.6 hours.

**Does it replace anything?** No.
