---
title: Calibrate kinetic controls separately on direct and gradient-guided fluid banks
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/control.py
licence: Apache-2.0
models: HEG2D
formulas: nodal-energy-partition, kinetic-guide-distribution, signed-kinetic-controls, stratified-signed-chain-errors
tests: Frozen 128/31 pilot fit on six direct and four guided jobs. Ten disjoint jobs tested the frozen controls and partition. Refit diagnostics also ran on 64 and 128.
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

**What it does**

[control.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/control.py#L39-L120) on `codex/heg-cross-motion` estimates one coefficient per sampler for the polarized Cross fluid. For energy $E$ and control $C$, subtract $\beta C$ with $\beta=\sum_j S_{EC,j}/\sum_j S_{CC,j}$, where $S_j$ is the within-job covariance of the means from joint chain deletions. This keeps between-twist offsets out of the fit. Use the [regularized pinned diagnostic](../formulas/signed-kinetic-controls.md) for direct sampling and raw kinetic balance under the [tilted sampler](triangular-kinetic-checks.md). A separate [core and tail decomposition](../formulas/nodal-energy-partition.md) uses both laws.

**How to use it**

From `research/heg-periodic-fields` with the [direct statistics](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/readout.py#L18-L90) for X0–2 and [guided statistics](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/guidecheck.py) for repetitions 11–12 at twists 10 and 11, run

~~~bash
source motion/env.sh
nice -n 18 python3 motion/control.py fit
~~~

Only after X3–5 and guide 13–14 are available, run `nice -n 18 python3 motion/control.py score`. It reads the original `work/day` and `work/grid` banks, verifies the frozen fit against the original calibration inputs and records the paired change, leverage, signed extremes, starts, blocks and joint covariance. [Scoring and CLI](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/control.py#L225-L267).

For the separate Refit fluid, [refitguide.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/refitguide.py) combines R0/R1 with a gradient guide, then [mobile.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/mobile.py) adds independent direct chains with tapered kicks and a second Gaussian Metropolis step. From the same environment with the frozen Refit and R0/R1 banks run

~~~bash
nice -n 19 python3 motion/refitguide.py --cell 64 31 --cell 128 31
nice -n 19 python3 motion/mobile.py --cell 64 31
nice -n 19 python3 motion/mobile.py --cell 128 31
~~~

**Limits**

In the [saved fit](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/controlFit.json) the pilot correlations were only .096 direct and .051 guided. Removing a guide job reversed the coefficient sign in two of four cases. The [Cross holdout](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/control.json) direct minus guide difference was +.003 ± .149 µHa/e before adjustment and −.001 ± .147 after it. Frozen coefficients reduced the individual SEs by about 2%. The direct holdout energies were visible before designing this analysis. A finite-difference curvature probe can encounter another node, and control calibration alone establishes no energy gain. [Details](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/control.md).

On the separate [64](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/mobile64r31b0_1x4096.json) and [128](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/mobile128r31b0_1x4096.json) Refit jobs, Mobile entered the region $q>30N$ of high squared score $q=|\nabla\log|\psi||^2$ in scaled coordinates 44 and 37 times, respectively, compared with 19 and 5 on twice as many original direct draws. Its estimated probabilities agreed with reweighted guide results. Entries can cluster. Direct B still has problematic tails. These checks prompted by the 64-electron discrepancy concern Refit only. See the [kinetic report](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/kinetic-results.md).

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).
