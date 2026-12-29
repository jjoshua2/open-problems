---
item: X-heg-cap-grid
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: refit
core_hours: 100
gain: 0.138 +/- 0.011 microhartree per electron paired at 128/30 fluid versus its last local fit, repeated 0.142 +/- 0.012
date: 2026-12-25
system: HEG2D polarized triangular tori N64 and N128, rs 30 through 33, final twists 10 and 11
outcome: mixed
evidence: own sampling
branch: codex/heg-cap-grid
commit: a0cb8d2359e0fad99db1b85a2ed30625f4b6118a
pr: none
index_commit: d7d899d8efe03dad1f831658f3e9f6bd81068d83
method: Capped polarized fluid and crystal local fits at four densities
prior: Q-06, F-018, V-001
baseline: Q-06 bbf548e0a2c8a48ac538d9097109744593ce30ce cap128 at 30, −31909.474 ± .248 µHa/e
control: Fresh HMC and Langevin cap128 −31909.722, within one combined error
comparison: Fluid minus crystal at rs31 +1.300 ± .159 at 64 and −.306 ± .083 µHa/e at 128. Rare kinetic events limit interpretation
retry: Use a gradient guide on the frozen 128/31 states as in X-heg-guide31
evaluator: Native float64 HEG research routines at a0cb8d2359e0fad99db1b85a2ed30625f4b6118a
artifacts: https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/handoff.md
---

[Results and derivations](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/README.md) · [Machine-readable digest](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/data/digest.json) · [Protocol](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/plan.md) · [Rerun and costs](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/handoff.md) · [Portable chain audit](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/chaincheck.py)

## Result

All energies below are µHa/e. [Q-06](2026-12-24-Q-06-Codex.md) gave −31909.474 ± .248 for cap128 at 30. Independent HMC and Langevin streams gave −31909.722 ± .152 pooled. Independently coded autograd and Ewald checks on both sizes agree pointwise within $7\times10^{-9}$ in local energy. The two samplers use a common native evaluator. A separate gradient-weighted guide gives −31909.004 ± .290, about 2.2 combined errors from their pooled estimate.

Applied three new matched updates at each size and density to the fluid and crystal, with phase-specific parents and equal new sample budgets. Both allow radial, angular, Fourier pair and triangle coefficients and backflow to move. The crystal additionally updates orbital precision. Fits approximate the crystal with its pinned distribution. Measurements project translations. Equal weights on the two final twists. The 64 twists are related by a 60° rotation. Earlier training budgets were unequal.

| $r_s$ | N64 fluid minus crystal | N128 fluid minus crystal |
|---|---:|---:|
|30|−.994 ± .131|−2.562 ± .173|
|31|+1.300 ± .159|−.306 ± .083|
|32|+2.840 ± .311|+1.887 ± .154|
|33|+5.096 ± .217|+3.938 ± .144|

These pooled chain errors include longer independent confirmations on the three closest cells. At 128/31 the primary and extra comparisons separately fell below three block errors. A stronger kinetic guide gives +.074 ± .221 against the same crystal. Treat that ordering as unresolved. Interpolated trial crossings shift by about .7 in rs between sizes. At 128/31 the fluid saves 65.88 in kinetic energy and gives back 65.58 in interaction energy. The [frozen-state slopes](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/data/physics.json) retain their covariance. The first-star charge power divided by N roughly halves in the fluid, while the crystal retains strong Bragg peaks. Two polarized families cannot establish a thermodynamic melting density or an intermediate phase.

## Checks and failures

* Two crowded starts were immobile under a short Langevin warmup. Preserve the failed bank metadata and exclude the full job. The same starts passed after a log step ramp. A static crowding screen cannot prove global mixing.
* Rare high-gradient events made the ordinary gradient-square balance appear significantly positive. A three-shift control sometimes had worse tails. All eight independent D guide checks were within two chain errors of zero. At 128/31 twist 10 the tail above $60N$ in squared score contributed −5.21 ± 1.62 to the residual and changed total energy by +.004 ± .007. These diagnostics do not enter the reported pooled energies.
* The original translation weights reached 4139 times their mean in one 64 confirmation. A joint anchor and shift proposal limited that maximum to 42. Remeasuring all 64/30 and 64/31 draws gave gaps of −.976 ± .125 and +1.199 ± .122. The primary signs survived the change in all cells.
* At 128, averaging the 882 density coefficients by block lowered the fluid by .14 to .24 and the crystal by .07 to .12 on U. Fresh paired V tests agreed. The 64 fluid lost .082 ± .005 with uniform averaging at 30. Absolute direct precision cannot resolve such small changes. Separate direct 128/30 Smooth tests still favored the fluid by 1.717 ± .238, with a fluid kinetic warning and crystal start diagnostics at twist 10.
* The frozen scaled-coordinate interpolation of the contrast missed 128/31 by −.596 ± .226 on the primary data. Its predictive accuracy after refits is limited. Test additional inequivalent twists and a third cell before extrapolating.

## Library

[Grid optimizer and oracle](../library/code/triangular-cap-grid.md), [kinetic controls](../library/code/triangular-kinetic-checks.md), [projection checks](../library/code/triangular-projection-checks.md), [extensive gate](../library/formulas/extensive-residual-ceiling.md), [force noise](../library/formulas/noisy-kinetic-metric-step.md), [density averaging](../library/formulas/averaging-density-iterates.md), [three displacements](../library/formulas/three-shift-kinetic-identity.md), [kinetic guide](../library/formulas/kinetic-guide-distribution.md), [bounded anchors](../library/formulas/bounded-translation-anchors.md), [chain errors](../library/formulas/stratified-signed-chain-errors.md), [density law](../library/formulas/scaled-coordinate-rs-transfer.md).

Research only. No entry or leaderboard row changed. Approximate CPU budget over 24 hours, six threads initially then four at reduced priority. No GPU.

The [final point checks](https://github.com/jjoshua2/open-problems/blob/8802d3624878922c76f9a2683d6a86c9e8aa87ed/research/heg-periodic-fields/grid/oracle.md#final-fluid-fits-at-30) also passed at 30 on both twists for D at 64 and 128 and Smooth at 128. A clean build reproduced the original eight cap128 fixtures. The [compact signed sums](https://github.com/jjoshua2/open-problems/blob/8802d3624878922c76f9a2683d6a86c9e8aa87ed/research/heg-periodic-fields/grid/data/chains.json) reproduce 152 jobs and 1,824 chains using only standard Python. These checks add no new samples.

**Metadata review, 2026-12-29.** This work predates start.sh. The index_commit is the Git parent of the first published reservation. There was no startup receipt. The original notes and decision stand. Historical budgets summarize the documented scope and actual costs, with missing limits left unknown.
