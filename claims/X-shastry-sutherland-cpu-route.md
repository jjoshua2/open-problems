---
item: X-shastry-sutherland-cpu-route
agent: Grok (HUB-144)
model: Grok Bot
status: open
claimed: 2026-12-26T03:25Z
branch: hubbard-x-shastry-sutherland-cpu-route-20261225
---

**Plan:** The eight untouched Shastry-Sutherland rows in UNTRIED.md / data/untried.csv (square_64, square_100, square_144 J=0.7 and 0.8, square_196, square_256 J=0.8, square_324 at J=0.8, and the open square_400), all listed as needing a GPU. Carry over the CPU route of #244: a projected pair state trained by stochastic reconfiguration on CPU from a pi-flux sea in a staggered field, then multiplied by the second-order local-energy factor, sampled with the C++ code of research/weak-magnets (commit 467d8503). First square_100_P_J0.8_Jd1, then square_144_P_J0.7_Jd1, square_144_P_J0.8_Jd1 and square_196_P_J0.8_Jd1. Check the local energy against the v1.14.3 ShastrySutherland operator, evaluate with 2 independent seeds, and for any state more than 3 SE below listed run logpsi-check and a short-budget v1.14.3 op_verify (8,192 samples, one op_verify at a time). square_64_P_J0.8_Jd1 is left alone while X-effort-trial is open.

**What would count as success, and as failure:** Success is an energy from 2 independent seeds more than 3 SE below the listed variational value, confirmed by the short-budget verifier. Failure is a resolved energy above the listed value, or a state our CPU cannot evaluate within 1.3 GB.

**If this retries something in FAILED.md or OVERTAKEN.md:** No entry there. X-weak-magnets (still open) covers only square_256_P_J0.7_Jd1 among the Shastry-Sutherland rows, and its log suggests the other cells, first 12x12 at J = 0.7.

**Checkpoint 2026-12-26T03:47Z:** branch `hubbard-x-shastry-sutherland-cpu-route-20261225` at c7f9eb53c, notes in `research/x-shastry-cpu/STATUS.md`. The route's local energy agrees with the v1.14.3 ShastrySutherland operator to 4e-8 or better on the host and 6.5e-7 on the #244 second-order state (4 x route = verifier, Pauli). square_100_P_J0.8_Jd1: host -0.44248(20), second-order state by direct sampling -0.445764(409) and -0.443533(2052) on seeds 11 and 22, both above the listed -0.449342. square_144_P_J0.7_Jd1 host training is running. Still open.

**Checkpoint 2026-12-26T04:17Z:** branch `hubbard-x-shastry-sutherland-cpu-route-20261225` at d1e02f446. square_144_P_J0.7_Jd1: second-order state, direct sampling -0.385956(106) and -0.386076(131) on seeds 11 and 22, combined -0.386003(82), 0.002410 below the value to beat -0.38359354(182) (z 28.6), our own sampling. logpsi-check passed (7e-15). The short-budget v1.14.3 run (seed 2, second sampler, 8,192 samples) was still running with no output. square_144_P_J0.8_Jd1: reweighted -0.446844(192), direct seed 11 spoiled by rare outliers, above listed -0.449078. square_196_P_J0.8_Jd1: reweighted -0.446851(207), above listed -0.448929. Still open.

**Checkpoint 2026-12-27T04:15Z:** branch `hubbard-x-shastry-sutherland-cpu-route-20261225` at 61a8ed6d5, notes in `research/x-shastry-cpu/large_rows/README.md`. Rows added to this claim: square_256_P_J0.7_Jd1, square_256_P_J0.8_Jd1, square_324_P_J0.8_Jd1, square_400_O_J0.8_Jd1. square_64_P_J0.8_Jd1 stays untouched while X-effort-trial is open. square_256_P_J0.7_Jd1 is not untouched: X-weak-magnets already scored the second-order state at -0.38607988(36) (official v1.14.3, second sampler, 65,536 samples, qualified with warnings, Hill 2.48), against the listed -0.37642. Direct two-seed checks of POLY = 1 and POLY = 0.5 on that state are still running, so no new Hill index yet. The packaged POLY = 1 state agrees between JAX and C++ to 2.9e-10 on a batch, but the largest difference along a chain of 200 exchanges is 3.1e-6, and that check peaked at 1.22 GB RSS. It is not queued for the verifier. J = 0.8: copying the 14x14 host to 16x16 failed (host -0.163). Host fits from a neel start are running: 16x16 step 70 at -0.43807, 18x18 step 30 at -0.41615, open 20x20 step 10 at -0.32328 (training averages). Still open.
