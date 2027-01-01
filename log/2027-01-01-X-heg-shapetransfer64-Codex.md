---
item: X-heg-shapetransfer64
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: 9.4
gain: .09048 +/- .00454 fluid and .12867 +/- .00527 crystal in µHa/e for mapped triangles by paired price
date: 2027-01-01
index_commit: 263565cc279bcc0f2c53a61ed68da17bb3461635
system: HEG2D polarized triangular research torus N64 rs33 final twists 10 and 11 with N128 donor
method: Transfer only radial triangle coefficients by shape with local kinetic projection and compare an independent 64 fit on the same density response
prior: Q-06, F-033, V-096, X-heg-shape33, X-heg-response33, X-heg-strong33, X-heg-dilation33, X-heg-share33
baseline: Frozen 64 Shared from fd2b88eda69bc9341508aa7c2710e8f04dd641a3. Earlier local gap +1.837 ± .207 µHa/e. N128 combined Shape gap +.435 ± .138.
control: 2304 target gradient checks, 60 degree rotation and 53 signed high-influence stencil tests passed. G10 refit energy time warning reversed on repeat, C10 maximum price row share .30. Midpoint missed against local refit.
comparison: Relative to a common 64 Core the mapped field recovers 67.8 ± 2.3% G and 77.0 ± 1.9% C of the refitted shape gain. Additional refit savings .04303 ± .00347 G and .03837 ± .00345 C paired. Direct refit gap G minus C +2.003 ± .201 µHa/e.
retry: Fit the residual after freezing the transferred field. Check the much smaller 128 gap for twist sensitivity before extrapolation.
outcome: helped
evidence: own sampling
evaluator: Native d7d6ed936295aa8c2ea7490f5b8b73afe3e58127, research-stable bcf4ff03 and upstream 83528b6f checked. No QMBL row.
artifacts: https://github.com/jjoshua2/open-problems/blob/84932ce6186c2fb2bcf202e409e5907cbb2b189e/research/heg-periodic-fields/map64/README.md
branch: codex/heg-dilation33
commit: 84932ce6186c2fb2bcf202e409e5907cbb2b189e
pr: none
---

[Protocol](https://github.com/jjoshua2/open-problems/blob/84932ce6186c2fb2bcf202e409e5907cbb2b189e/research/heg-periodic-fields/map64/plan.md) · [Results and limitations](https://github.com/jjoshua2/open-problems/blob/84932ce6186c2fb2bcf202e409e5907cbb2b189e/research/heg-periodic-fields/map64/README.md) · [Replay](https://github.com/jjoshua2/open-problems/blob/84932ce6186c2fb2bcf202e409e5907cbb2b189e/research/heg-periodic-fields/map64/replay.md) · [Ratios](https://github.com/jjoshua2/open-problems/blob/84932ce6186c2fb2bcf202e409e5907cbb2b189e/research/heg-periodic-fields/map64/results4.json) · [Method](../library/formulas/shape-field-transport.md)

| Attempt | Evidence |
|---|---|
| Frozen map | 263 target labels with matches. Zero energy fitting of the donor vector. Re-estimate projection, center and Core on the target. |
| Local 2 screen | Reuse of known parent coordinates. Mapped .086/.145 G/C, refit .137/.181 µHa/e. |
| Batches 1,3 | 524288 fresh observations on the mapped state. Direct G −29232.124 ± .139, C −29234.133 ± .151. Raw paired gains .0705 ± .0175 and .1302 ± .0235. |
| Batches 2,4 | Same effort on refit. G −29232.168 ± .145, C −29234.171 ± .140. Raw paired gains .1291 ± .0207 and .1974 ± .0276. G10 half differences −1.38 ± .30 and +1.36 ± .20. |
| Secondary midpoint | Paired on all banks. Lost .00524 ± .00174 G and saved .00060 ± .00173 C relative to the refit. No direct midpoint run. |

Full normalized direct and paired estimates stay separate. Larger common-block gap error .215 for the refit. C shape correction lowers first-star power even while saving energy. Crystal weight ESS .539 to .587. Four CPUs pinned 16,18,20,26 nice 19, no GPU. Timed jobs each below .3 GiB RSS. Budget estimated from CPU receipts. This is a finite research-cell transfer with a calibrated target background.
