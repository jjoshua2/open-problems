# How well did adaptive allocation transfer?

**It cut energy and storage in both paired tests.** It needs more multiplets on busy bonds. With an absolute ceiling of 320, a separate compression removed about one in nine projected coefficients while keeping 98.93% of the energy gain from P256 to P320. All results are from one open 102-atom chain at one bohr.

![Actual ranks along the chain for the four comparisons](ranks.svg)

[Per-state data](allocation.csv) · [Growth data](growth.csv) · [Storage calculation](SECTOR_COST.md) · [Commands](REPLAY.md)

## Same source and truncation direction

For each source, compute Schmidt weights of **whole spin multiplets** at every cut and sort them largest first. For a nominal flat request D, clip each request at its source rank. The adaptive rule starts with one multiplet per cut and repeatedly takes the largest next weight divided by 2r+1, the cost of raising local rank r by one in the sum of squares. The [frozen rule](https://github.com/jjoshua2/open-problems/blob/bf1099267a2276c59b68ba96e9cbdcd2c837ca6c/research/hchain-320/PLAN.md) spends 97% of the flat squared-rank budget. It was chosen after the [lower-budget experiment](../hchain-256/COMPRESSION.md). No energy enters the planner.

Each pair compresses the same source from right to left using [trial.py](trial.py). F is flat and A is adaptive. Positive gain means lower normalized energy with the 1e−17 MPO. Storage counts all dense spin-projected block entries, including explicit zeros. Also see [allocation.csv](allocation.csv) for direct tensor bytes, per-cut overruns and infidelity. The H prefix denotes one additional constrained variational sweep on each arm.

| Source | Comparison | Measured peaks, F → A | Projected coefficients, F → A | Saved | Gain (µHa/atom) |
|---|---|---:|---:|---:|---:|
| P256 | [F200 vs A200](b200/direct.log) | 203 → 235 | 5,287,187 → 5,144,394 | 2.70% | 0.269634 |
| P320 | [F256 vs A256](b256/direct.log) | 260 → 304 | 8,341,861 → 8,244,474 | 1.17% | 0.101694 |
| P256 | [HF200](b200/HF.log) vs [HA200](b200/HA.log) | 200 → 235 | 5,218,337 → 5,098,999 | 2.29% | 0.214162 |
| P320 | [HF256](b256/HF.log) vs [HA256](b256/HA.log) | 256 → 302 | 8,258,021 → 8,140,402 | 1.42% | 0.080768 |

Sequential compression can exceed a requested rank by a few multiplets. For example, A256 requested at most 302 and reached 304. The largest local overrun was eight. [The constrained refits](fit_caps.py) use native site-dependent caps and PureSVD. Both refitted pairs satisfy all requested bounds. This distinction matters for a per-bond memory limit. Projected coefficient count measures storage, with no claim about peak working memory or speed.

Against the older independent checkpoints, HA200 gains 0.201841 µHa per atom over P200 and HA256 gains 0.074916 over P256. Their coefficient counts are 2.09% and 2.21% lower, respectively. Both required a more expensive source. The larger source also biases a comparison with a state grown from smaller ranks. The flat comparisons above control for that.

**Overlap is a poor stopping test for the refit.** From A200 to HA200 the infidelity to P256 rose from 5.68 to 9.29 parts per million. From A256 to HA256 the corresponding change was 1.45 to 2.18. Both energies fell. An energy optimum within a restricted family can be farther from a particular approximate source than a direct compression.

## Holding the peak at 320 or below

The [secondary test](https://github.com/jjoshua2/open-problems/blob/9bcfedc4edd91f0b161c5ffa382aefb7b210d43d/research/hchain-320/PEAK.md) starts from P320. It allows 90% of its squared-rank sum for the **requests**. The largest uniform request that fits is 303. Adaptive allocation leaves the central region intact and reduces the edges. The share retained below is (E(P256) − E(state)) divided by (E(P256) − E(P320)). It is a share of this particular improvement, never a measure of closeness to the exact ground state.

| State | Actual peak | Projected coefficients | Saved vs P320 | Loss vs P320 (µHa/atom) | Gain retained |
|---|---:|---:|---:|---:|---:|
| P320 | 320 | 13,117,154 | 0 | 0 | 100% |
| [F320](b320/direct.log) | 305 | 11,716,696 | 10.68% | 0.026049 | 83.58% |
| [A320](b320/direct.log) | 320 | 11,936,863 | 9.00% | 0.000735 | 99.54% |
| [C320](b320/C.log) | 320 | 11,621,527 | 11.40% | 0.001697 | 98.93% |

A320 passed all three predeclared thresholds of peak ≤320, savings ≥5% and retention ≥75%. F320 also passed those thresholds. A320 used 1.88% more coefficients than F320. Its realized squared sum was 8,621,622 versus 8,605,864 requested, so the planning budget is not an exact cap on that sum.

The separate [C320 correction](https://github.com/jjoshua2/open-problems/blob/4437c46303ce4d52f6d83bcdcefbd4a7271778bd/research/hchain-320/SIZE_PLAN.md) targets 99% of F320's **measured** coefficient count with a 320 ceiling. It beats F320 by 0.024351 µHa per atom with 0.81% fewer coefficients and 1.39% fewer reduced tensor bytes. It gives up 0.000963 µHa per atom relative to A320. This is exploratory because the storage margin was chosen after measuring F320 and A320. None of the three compressed states had any extra fitting.

## Pricing a rank by both neighbors

[The exploratory planner](https://github.com/jjoshua2/open-problems/blob/ba321e16f8c0e0b6c8dc551fdf2e0260545123e2/research/hchain-320/SECTOR_PLAN.md) replaces the squared-rank approximation with a lookup table of projected coefficient costs for each pair of adjacent prefixes of the **original** multiplet spectra. See [the sector formula](SECTOR_COST.md). If Tᵢ(r) is the tail at rank r and Mᵢ(q,r) is the table for the site between successive cuts, [sector_dp.py](sector_dp.py) computes

$$
V_i(r)=T_i(r)+\min_q\left[V_{i-1}(q)+\lambda M_i(q,r)\right].
$$

Both exterior ranks are one. Backtrack the minimizing path and bisect the nonnegative penalty λ. For target B, the final penalized minimum minus λB is a lower bound on the **planning loss** of any feasible prefix schedule. Retain the best feasible path seen. Integer costs can skip B. The float64 gaps below refer only to the proxy on these spectra. They imply no bound on the contracted energy or final infidelity.

| Schedule | Predicted count / target | Proxy above dual bound, fraction of proxy | Actual count | Difference vs greedy | Gain vs greedy (µHa/atom) |
|---|---:|---:|---:|---:|---:|
| [C200](b200/dp.json) | 5,100,277 / 5,101,790 | 0.147% | 5,146,140 | +1,746 | +0.013216 |
| [C256](b256/dp.json) | 8,156,775 / 8,160,526 | 0.243% | 8,246,710 | +2,236 | +0.002558 |
| [C320](b320/dp.json) | 11,599,027 / 11,599,529 | 0.122% | 11,621,527 | −315,336 | −0.000963 |

C200 and C256 lowered the proxy by 3.60% and 3.02% at the greedy plans' predicted costs. **Both missed equal realized storage** by about 0.03%. Repeated truncation changes the sectors, so the exact price of a hypothetical layout can differ from the price of the resulting state. This is why C320 used a reserve. [Small exhaustive tests](test_dp.py) cover 1,800 layouts, 600 penalized optima and 120 constrained optima.

## Using the smaller schedule to grow a state

The [extra growth experiment](https://github.com/jjoshua2/open-problems/blob/a29f4f43f8e4dd877cd55359f008c9c30616c2c6/research/hchain-320/GROWTH_PLAN.md) tests whether an allocation obtained from P256 is still useful **during** training. It reuses the [A200 requests](b200/caps.csv). [Multiplying by 1.597](transfer.py) and rounding down fits within 97% of P320's squared-rank sum. The first and last two cuts keep their original ranks. For example, the [new requests](transfer/transfer.csv) use 221 multiplets on cut 11 and 373 on cut 51. The highest request anywhere is 375.

Both arms start from P320 and perform one backward two-site sweep using the same 1e−9 training operator, zero noise, PureSVD, a 1e−10 Davidson threshold and four threads. The only change between arms is the array of caps. Each state is then normalized in the 1e−17 energy contraction.

| State | Peak | Projected coefficients | Total energy (Ha) | Gain vs P320 (µHa/atom) |
|---|---:|---:|---:|---:|
| P320 starting point | 320 | 13,117,154 | −34.774076294300 | 0 |
| [U320, flat continuation](transfer/U320.log) | 320 | 13,108,637 | −34.774076017421 | −0.002715 |
| [G320, transferred profile](transfer/G320.log) | 375 | 12,921,979 | −34.774079152024 | +0.028017 |

G320 beat U320 by **0.030731 µHa per atom** and used **1.42% fewer projected coefficients** and **3.29% fewer reduced tensor bytes**. The flat continuation lost energy accuracy relative to the already polished P320, which is possible after returning to the looser operator. The transferred profile beat both comparisons. These arms match the number of sweeps and training settings. Peak rank, computational cost and elapsed time can differ. Repeating this at a new spacing would test whether the useful part is the shape of the schedule or its tuning to this cell.
