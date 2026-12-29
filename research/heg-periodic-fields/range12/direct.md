# Direct measurements of the two-range states

All energies in µHa per electron. These are fully polarized triangular 2D HEG torus problems at $r_s=32$. G uses the fluid determinant. C uses signed translation projection of a crystal. Both have the [same complexity](plan.md) of angular correlations. Each retains its own Refit nodes. The primary quantity is the ordinary local energy, equally averaged over final twists 10 and 11, repetitions, and sampling methods. One chain jackknife error after ±, conditional on these trials. The block column is the largest pooled error for blocks from 8 through 2,048 retained steps. None of these is a leaderboard evaluation.

| N | Panel | G | C | G − C | Block on gap |
|---:|---|---:|---:|---:|---:|
|64|First|−30077.770 ± .192|−30078.319 ± .241|+.549 ± .308|.314|
|64|Repeat|−30077.843 ± .226|−30078.325 ± .172|+.482 ± .284|.273|
|64|Combined|−30077.807 ± .148|−30078.322 ± .148|**+.515 ± .209**|.206|
|128|First|−30066.081 ± .149|−30065.073 ± .164|−1.008 ± .221|.220|
|128|Repeat|−30066.017 ± .166|−30064.691 ± .166|−1.326 ± .235|.233|
|128|Combined|−30066.049 ± .112|−30064.882 ± .117|**−1.167 ± .161**|.160|

[First](data/direct0.json) · [Repeat](data/direct1.json) · [All 32 jobs](data/direct01.json) · [Independent reduction](data/ledger01.json) · [Source sampler](../flex24/innerdirect.py)

| N | Twist 10 gap | Twist 11 gap | Direct HMC gap | Guided HMC gap | Alternative weighting |
|---:|---:|---:|---:|---:|---:|
|64|+.440 ± .283|+.591 ± .309|+.365 ± .296|+.665 ± .296|+.538 ± .209|
|128|−1.357 ± .224|−.977 ± .232|−1.186 ± .223|−1.148 ± .234|−1.155 ± .161|

The smaller cell is unresolved under the three-error rule. At 128 the fluid wins in both independent sets, both twists, both sampling methods and all eight individual job pairs. The direction is stable under a [signed normalization bridge](data/mixture01.json) using the same samples. The trial gap changes by −1.682 ± .264 between the two sizes. This size dependence is large compared with the differences between several correlation models. Two sizes do not locate a melting point.

## Previous predictions and benefit of the second factor

Relative to the [two earlier predictions](../flex24/inner-results.md), the new 128 gap differs by −.054 ± .207 from the Refit banks and −.127 ± .209 from the Wide banks. At 64 it differs by +.296 ± .269 from the Refit banks. All comparisons use independent trajectories and hold the trial fixed.

Wide contains one fitted angular field at relative length 1. Inner or Short adds a second capped field at .72. On these new paths Wide can be recovered by an exact amplitude ratio. Replacing the new local energy by the integrated gradient-price form reduces the noise on the paired gain. Both forms are reported. The precise paired error does not carry to either absolute energy.

| N | State | Wide minus Inner, local | Same gain, price | Local minus price | Kinetic energy |
|---:|---|---:|---:|---:|---:|
|64|G|.976 ± .055|1.047 ± .015|+.071 ± .053|2179.61 ± 1.10|
|64|C|.587 ± .059|.568 ± .011|−.018 ± .059|2246.17 ± 1.45|
|128|G|1.104 ± .046|1.105 ± .016|+.001 ± .045|2184.04 ± .89|
|128|C|.570 ± .047|.592 ± .010|+.022 ± .046|2251.44 ± .99|

## Kinetic and motion diagnostics

The bridge leaves kinetic balance free to fail. It integrates out the translation proposal origin and estimates the actual relative normalization of the direct and gradient-guided laws. The overlap statistic $4\langle u(1-u)\rangle$ is at least .9949 in every job pair. With this estimator the kinetic residuals $B$ for G and C are +.59 ± 2.67 and +3.64 ± 3.01 at 64, +.23 ± 2.22 and +.66 ± 2.08 at 128. The [three weak equations](estimates.md) are each within two chain errors of zero in the four primary phase means. In the direct fluid B itself can have infinite variance. Use the bridge, guided and weak tests together.

The job flags are important. At 64, seed 70000010 has a Bragg start difference. Seed 70001003 has a +30.39 ± 8.45 B time difference, and 70001011 a price time difference. At 128, 70000102 has a +1.767 ± .569 energy start difference and a −.0231 ± .0062 first-moment weak residual. Seed 70000113 flags kinetic energy by start, and 70001101 flags kinetic energy and B by start. In particular, **the pooled guided 128 G start contrast in B is −15.43 ± 5.00**. In the bridge it is −5.40 ± 4.35. The pooled primary gap's start contrasts are −.027 ± .425 and +.608 ± .317 for 64 and 128, its time contrasts −.217 ± .413 and −.461 ± .323. Multiple diagnostics were inspected. All chains and all flagged samples remain. These tests cannot establish equilibration. Check longer dispersed guided starts at 128 before relying on finer absolute differences.

At each size there are 16 jobs of 12 chains with 4,096 discarded and 4,096 kept steps, or 786,432 draws. The maximum sampled guide and pinned gradient, tail occurrences, distinct occurrences, chain coverage, minimum and mean acceptance, hold lengths and every start and time contrast are in the per-job audit files, for example [70001101](data/auditnewInner70001101.json). The highest absolute statistical influence was checked by signed, unnormalized fourth-order differences [at 64](data/pointsinner64_01.json) and [at 128](data/pointsinner128_01.json). In both sizes the most influential crystal observation had negative weight. Holding the denominator fixed, the discrepancies on the weighted kinetic contribution change a job mean by less than .000002 µHa/e. That numerical check is limited to these four observations.

| N | Min weight ESS fraction | Min sign | Max relative weight | Energy influence variance | Integrated time | Effective draws/s | Wall seconds | Peak KiB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|64|.541|.955|42.64|2744–4770|1.72–2.63|74–97|4306|184816|
|128|.642|.992|53.98|1379–1623|2.43–3.34|21–26|11423|247524|

Energy influence variance is in squared µHa/e. The weight ESS ignores time ordering. Effective draws/s uses the integrated autocorrelation of the signed ratio influence and the generation and measurement wall time. For paired postprocessing files the rate covers only that analysis step. Timings exclude most archive writes.
