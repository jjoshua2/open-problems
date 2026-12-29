---
item: X-heg-flex-tail
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: 77
gain: 6.354 +/- 0.079 and 3.968 +/- 0.078 microhartree per electron over Flex at 128/31, paired on new paths
date: 2026-12-28
system: 2D HEG polarized triangular N64 and N128 rs30 through 33 twists 10 and 11
outcome: mixed
evidence: own sampling
branch: codex/heg-flex-tail
commit: 695a67e179783d4868829bd9324cfdf272c7d16d
pr: none
index_commit: ab15b1cc12b361d30b56b368e855599703bddb4a
method: Flex kinetic tail test and bounded local angular fields
prior: Q-06, X-heg-cross-motion
baseline: Flex and Refit at c8b932d92262c04d91c1c047c6580482bd360de4
control: Fresh Flex 128/31 gap −.026 ± .075, opposite twist signs
comparison: Wide savings on new 128/31 paths 6.354 ± .079 and 3.968 ± .078 µHa/e versus Flex
retry: Measure two ranges at 32 and isolate support at matched count, X-heg-range-direct
evaluator: Native float64 HEG research routines at 695a67e179783d4868829bd9324cfdf272c7d16d
artifacts: https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/replay.md
---

# Local angular correlations move the finite trial crossing

[Research note](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/README.md) · [Exact commands and budgets](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/replay.md) · [Claim](../claims/X-heg-flex-tail.md) · [Previous work](2026-12-27-X-heg-cross-motion-Codex.md). Baseline c8b932d92262c04d91c1c047c6580482bd360de4. All numbers below are µHa/e with one Monte Carlo chain error. G minus C means polarized fluid minus translation-projected polarized crystal. Research cells, our own sampling and separately marked reweighting. No verifier or leaderboard measurement.

**The original result was inconclusive.** [Fresh Flex A3–8](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/motion/data/freshA3A8.md) at 128/31 gave −.026 ± .075 on 2,359,296 draws, bounded −.004 ± .078. Twist signs disagree. [Long tail pairs](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/motion/data/tail_summary.md) on Refit64, Refit128 and Flex128 have 393,216 draws per model per law. All pooled differences in the probability of q > 30N were within two errors. Refit64 twist 11 and Flex128 twist 10 have warnings. A [two-law bridge](../library/formulas/kinetic-normalization-bridge.md) without imposing balance gave B = +.88 ± 1.72, +.04 ± 1.43, −.97 ± 1.34. A simple [surface-tail correction](../library/formulas/nodal-surface-probability.md) helped on Refit64 and worsened Flex128. The proposed size scaling was inconclusive.

**New direct results.** On each side, fit the same set of [bounded angular invariants](../library/ideas/transfer-angular-invariants.md) on Flex at 128/31. The new scalar preserves every original node. A nonlinear local density control helped little. The [first Full correction](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/results.md) had a 1.795 ± .38 HMC versus guided gap discrepancy, persisting without the translation integral. The next pair differed by .165 ± .407. The [597-term extension](../library/code/angular-fit-panels.md) used A0–2 for the metric, A3–4 for forces and A5–8 for screening. Transfer unchanged to the 128/32 Refit states.

| N/rs | G | C | Gap | Block SE | G and C parent savings |
|---|---:|---:|---:|---:|---|
|[128/31](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/wide-results.md)|−30963.040 ± .082|−30960.681 ± .089|−2.359 ± .121|.122|6.354 ± .079 and 3.968 ± .078|
|[128/32](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/at32-results.md)|−30064.870 ± .099|−30064.387 ± .086|−.483 ± .131|.124|6.326 ± .068 and 3.839 ± .066|

At each density use two triplets of distinct direct HMC, guided HMC and MALA runs. Each job has 12 paths with 4,096 saved points. Seeds, burns, chains, derivative checks, weight and lag statistics are in the [cards](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/data). At 32 the first set alone missed three errors. One individual guided twist reversed. Four jobs at 31 and seven at 32 have flags. The [three-source kinetic audit](../library/code/three-source-kinetic-audit.md) at 31 and 32 gave +1.09 ± 1.70 and +1.67 ± 1.52 for the fluid. Raw B has severe tails. [Tail and order checks](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/fresh-diagnostics.md) retain the 31 start contrast and the MALA tail concern at 32 twist 10.

**Reweighted transfers.** [Original R paths](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/grid.md) across 30–33 gave trial crossing estimates 31.407 ± .070 at 64 and 32.365 ± .062 at 128. At 32, gap +.780 ± .165 and −.573 ± .126. Both tested savings predictors have failures. Star and orientational order distinguish the trials even with similar long-wave charge powers. The two cells and two polarized families cannot establish a thermodynamic or third phase.

**A further paired improvement.** [One shorter range](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/inner-results.md) trained on Wide triplet 1 at 128/31 saved 1.095 ± .019 and .597 ± .011 over Wide on the other triplet. A [scalar control and cross-term check](../library/formulas/two-range-gradient-price.md) separate this from taking a larger step. At 128/32 reweighting fresh Wide paths gave G −30066.013 ± .100 and C −30064.973 ± .087, gap −1.040 ± .133. The independent Refit paths gave −1.113 ± .130 and the corresponding estimate at 64 was +.219 ± .169, unresolved. At 128 the independent R contrasts were −1.192 ± .177 and −1.034 ± .191 by twist. The second range preserved a fluid advantage at 128. It removed most of the apparent crystal advantage at 64. The R time and start splits remain warnings. The large size dependence precludes a melting or third-phase claim.

**Next.** Sample the combined wavefunction at both sizes at 32 with [the direct evaluator](https://github.com/jjoshua2/open-problems/blob/695a67e179783d4868829bd9324cfdf272c7d16d/research/heg-periodic-fields/flex24/innerdirect.py), fresh guide and direct streams, then repeat with new seeds. Test further nodal freedom separately. The [new sampler](../library/code/direct-two-range-sampler.md) passed eight short tests. Its long production energy is unmeasured. Also test a second 597-parameter solve at the original range with the same data split. Matched budgets distinguish a change in range from one more round of fitting. The work ran on four physical CPU cores with nice 19, no GPU, including split 3+1 reductions. Timed jobs used about 76.5 core hours. The largest individual peak was 586,452 KiB, with simultaneous peaks below 1 GiB by the process reports.

**Replay check.** A clean export reproduced all 20 compact reductions. An initial attempt at the direct short route exposed a missing capped library for 64 before it could sample. Adding the grid initialization stage fixed the route. The eight short path and derivative tests reproduced exactly apart from time and peak memory, with the native libraries rebuilt from source. The full day of sampling was run once. There are nine inherited library validation warnings and no additional ones.

**Metadata review, 2026-12-29.** This work predates start.sh. The index_commit is the Git parent of the first published reservation. There was no startup receipt. The original notes and decision stand. Historical budgets summarize the documented scope and actual costs, with missing limits left unknown.
