---
item: X-heg-range-direct
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: 39
gain: 0.591 +/- 0.013 and 0.468 +/- 0.013 microhartree per electron for the coupled 128 fluid and crystal over Short on fresh paths, then 0.458 +/- 0.030 and 0.152 +/- 0.012 from the selected window
date: 2026-12-29
system: 2D HEG polarized triangular research cells N64 and N128 rs32 twists 10 and 11
outcome: mixed
evidence: own sampling
branch: codex/heg-range-direct
commit: 1a26700e747bbc707bdff8e79637bb98cb3f6103
pr: none
index_commit: 5a65a1456abc26f2bf202b11ef7b6ad1155d6506
method: Direct two-range angular state and equal-count original-range refit
prior: Q-06, X-heg-flex-tail
baseline: Short at 695a67e179783d4868829bd9324cfdf272c7d16d. Reweighted 64 and 128 gaps +.219 ± .169 and −1.113 ± .130 µHa/e
control: Direct gaps +.515 ± .209 and −1.167 ± .161 µHa/e. Guided 128 fluid kinetic start warning persists
comparison: Shorter support alone saved .767 ± .010 and .465 ± .010 at 64, .759 ± .010 and .482 ± .010 µHa/e at 128
retry: Test the frozen dilation at 33 against both locally optimized phases
evaluator: Native float64 HEG research routines at 1a26700e747bbc707bdff8e79637bb98cb3f6103
artifacts: https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/README.md
---

Follow-up to Q-06 and X-heg-flex-tail (695a67e17). These custom tori have no corresponding official row. No entry changed. [Results, exact fits, checks and commands](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/README.md). Positive gains are savings in µHa/e. G is the fluid, C the signed translation-projected crystal.

**Independent verification.** [Short](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/direct.md), the earlier two-range state, gave G minus C +.515 ± .209 at 64 and −1.167 ± .161 at 128. The previous reweighted predictions were +.219 ± .169 and −1.113 ± .130. All eight individual 128 pairs favor G. Two repetitions, ordinary and gradient-guided HMC, disjoint chains, 1,572,864 retained. Marginalizing the translation origin and solving the guide normalization changes the gaps to +.538 ± .209 and −1.155 ± .161 on the same data. A guided 128-fluid kinetic start split of −15.43 ± 5.00 remains a caution. The alternative estimator gives −5.40 ± 4.35.

**Control.** [Matched second fits](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/matched.md) at length 1 and .72, both with 597 coefficients, use the same parents and training draws. The extra saving due to length alone is .767 ± .010 and .465 ± .010 (G,C) at 64, .759 ± .010 and .482 ± .010 at 128. The original-range refit also helps. Joint fitting in 1,194 directions and adding 866 local mixed products help further. [Mixed](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/mixed.md) on two fresh guided repeats gives +.622 ± .243 and −1.333 ± .190. Short to Mixed changes outer star alignment by less than two errors in all four cases. The fixed-axis response of the crystal and fluid remains distinct. There is no intermediate-phase claim.

**Selection and losses.** The bounded Ritz improvement on the first crystal panel was .018, below the .05 requirement, and the alternative log fit loses slightly to Ritz on C. Most of the extra fluid gain was step size. At 128/31, length .84 with damping .03 loses .180 and .225 over Mixed. Both phases selected .63 and .003 in [the sweep](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/data/windows31.json). Locked before evaluation at 32. [Transfer forecasts on Mixed and fresh local measurements](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/data/verifiedTarget.json) agree within 1.3 errors on the gaps. The fresh 128 guided values are −30067.053 ± .220 and −30065.637 ± .268. Fresh 64 values are −30078.831 ± .246 and −30078.510 ± .265. Keep the 64 sign reversal unresolved. The gain field uses paired gradient prices on each new law and does not describe absolute precision. The ordinary 64 C level actually rose relative to Mixed.

**Checks.** [Independent chain reduction](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/verify12.py), signed influence-point stencils, gradient prices, three weak kinetic equations and chain and time splits. The [64 G start failure](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/data/longstart.json) at twist 10 was +1.588 ± .332. Two new 8,192-burn jobs gave +.055 ± .472. Keep them separate. Other warnings, a failed analysis import, a scalar optimality test error and a job-label collision are [documented](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/replay.md). The latter three were corrected and checked. A clean archive reproduced compact results, kernels and four sets of short chains. No full verifier was run for these unsupported instances.

**Next.** At 33 test the [frozen dilation](https://github.com/jjoshua2/open-problems/blob/1a26700e747bbc707bdff8e79637bb98cb3f6103/research/heg-periodic-fields/range12/data/forecast.json) against independently relaxed parents. The predicted gaps are +1.530 ± .358 (64) and +.409 ± .319 (128) for the selected coefficients with all scaled coordinates and model parameters fixed. Transfer to a polarized square under X-heg-window21.

**Metadata review, 2026-12-29.** This work predates start.sh. The index_commit is the Git parent of the first published reservation. There was no startup receipt. The original notes and decision stand. Historical budgets summarize the documented scope and actual costs, with missing limits left unknown.
