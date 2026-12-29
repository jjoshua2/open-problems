---
item: X-heg-guide31
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: refit
core_hours: 12
gain: 0.372 +/- 0.010 microhartree/e paired over D fluid and 0.279 +/- 0.007 over D crystal at 128/31
date: 2026-12-26
system: 2D HEG polarized triangular cell N128 rs31 final twists 10 and 11
outcome: mixed
evidence: own sampling
branch: codex/heg-guide31
commit: 988dbc1d6747db8c4893ab3509b3b32319b6e96c
pr: none
index_commit: 8504f51e86ae986aaf26491b2700d5ab40f903ff
method: Gradient guide and crossed scalar fits at 128/31
prior: X-heg-cap-grid
baseline: D pair at 8802d3624878922c76f9a2683d6a86c9e8aa87ed, −.306 ± .083 µHa/e fluid minus crystal
control: Guided kinetic residuals −1.57 ± 1.34 and +1.10 ± 1.30 µHa/e
comparison: Guided D gap −.194 ± .115 µHa/e inconclusive. Paired savings over D .372 ± .010 and .279 ± .007
retry: Confirm Cross by sampling its own law as in X-heg-cross-motion
evaluator: Native float64 HEG research routines at 988dbc1d6747db8c4893ab3509b3b32319b6e96c
artifacts: https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/handoff.md
---

[Results](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/README.md) · [Protocol](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/plan.md) · [Digest](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/data/digest.json) · [CPU replay](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/handoff.md)

## Three independent guided repeats

Continue [X-heg-cap-grid](2026-12-25-X-heg-cap-grid-Codex.md) from 8802d3624. All energies in µHa/e. Research only. These custom triangular tori and twists have no corresponding leaderboard checkpoint in the index. No PR, entry or verifier measurement.

On 1,179,648 new draws, frozen D fluid −30956.181 ± .093, projected D crystal −30955.987 ± .069. Equal final twists give −.194 ± .115 for fluid minus crystal with max block error .119. Separately −.280 ± .165 on 10 and −.108 ± .161 on 11. The earlier ordinary gap was −.306 ± .083 and the earlier guide shared its crystal. No sharing here. Each of three new repeats favors fluid. **Inconclusive** by the registered three-error criterion.

Fluid kinetic residual −1.57 ± 1.34, crystal +1.10 ± 1.30. Bounded minus conventional projection +.011 ± .040 on the same configurations. Both signed normalization and centered numerator checks passed. Charge power differs by a factor of six. One 3.5-SE Bragg time split in crystal 5 twist 11, retained. The frozen contrast slope +2.134 ± .027 agrees with the older +2.135 ± .021. This leaves the thermodynamic interpretation open.

## Improvements and failures

The frozen Pool rule applies weights (.4,.3,.2,.1) to the earlier Smooth density vectors after removing sqrt(rs) at 30 through 33, then restores sqrt(31). It lowers the fluid by .132 ± .005 and crystal by .114 ± .004 versus Smooth, compared with .126 ± .009 and .113 ± .007 on U,V. Omitting 31 from the Fourier fit still saves .093 ± .008 and .092 ± .006. Only the Fourier block transfers. The remaining parameters retain their own 31 fits. Paired changes use signed integration by parts and preserve nodes. Their precision cannot be used for the absolute energies.

For Cross, fit only the Fourier block, using the projected energy itself. Price a damped direction with a metric from T and off-diagonal products between W,X,Y forces. The extra training data matter. Predicted gains .388 and .291 vs D. On held-out Z, observed .362 ± .016 and .306 ± .013. On new banks, .372 ± .010 and .279 ± .007. Cross exceeds Pool by .076 ± .006 and .057 ± .006 on those banks. Shrinkage vs the full step is worth only .002 and .001, and on Z the crystal shrinkage gain is inconclusive.

The best candidates guide31GCross and guide31CCross have **reweighted** estimates −30956.553 ± .094 and −30956.267 ± .070. Their difference −.286 ± .117 remains inconclusive. Only D received direct fresh sampling. Use the handoff to sample the two changed models directly. The registered density transfer predates all new results. The exploratory force rule was set after seeing part of batch 3 and before batch 4. No guide energies entered fitting.

[The retrospective panel](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/data/panel.json) shows a limit. Leaving out the target works at 128 for 31 and 32 but costs .21 to .30 at the edges. At 64/30 the same extrapolation costs .149 ± .012 fluid and .076 ± .018 crystal. Retain edge data. The original crystal weights can be heavy-tailed at 64. The [model check](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/data/models.json) passed all twelve changes of kinetic energy and Fourier derivatives, with maximum discrepancy below 1.1e-12.

All claims are conditional on the chosen states. [Exact controls](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/data/controls.json) distinguish signed and unsigned estimators, check weighted kinetic identities and reject negative delete-chain norms. Separate starts, time splits, tail, autocorrelation, block and resource details accompany each job. Four low-priority CPU threads, no GPU.

## Library

[Projected density response code](../library/code/projected-density-response.md), [linear smoothing](../library/formulas/linear-density-smoothing.md), [cross-batch force estimate](../library/formulas/off-diagonal-force-products.md), [projection normalization](../library/formulas/paired-projection-normalization.md), [bounded shifts](../library/formulas/bounded-translation-anchors.md), [kinetic guide](../library/formulas/kinetic-guide-distribution.md), [earlier amplitude averaging](../library/formulas/averaging-density-iterates.md), [signed ratios](../library/formulas/stratified-signed-chain-errors.md).

**Metadata review, 2026-12-29.** This work predates start.sh. The index_commit is the Git parent of the first published reservation. There was no startup receipt. The original notes and decision stand. Historical budgets summarize the documented scope and actual costs, with missing limits left unknown.
