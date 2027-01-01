---
item: X-heg-shape33
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: 15.3
gain: 0.16335 +/- 0.02074 fluid and 0.16602 +/- 0.02087 crystal in µHa/e, paired raw
date: 2027-01-01
index_commit: ec683df2d82cc8b56053db6629a1e1d778b26638
system: HEG2D polarized triangular research torus N128 rs33 twists 10 and 11
method: Radial shape bins for closed density triangles away from every exact Bragg leg with kinetic projection against existing pair and Bragg directions
prior: Q-06, V-096 (2D 26 at 30 missed), X-heg-window21, X-heg-response33, X-heg-three128, X-heg-long33
baseline: Frozen Response fd2b88eda69bc9341508aa7c2710e8f04dd641a3. G −29220.868 ± .127 C −29221.547 ± .116, G minus C +.679 ± .171 µHa/e.
control: Exact integer multiplicity and Laplace checks. Prior long screen and fresh direct trials passed. G10 stopped at absolute tolerance and was replayed at the same seed. Two near-node stencil misses and small weighted effects retained. C11 early gain larger in both repeats.
comparison: Fresh Shape G −29221.171 ± .127 C −29221.577 ± .141, gap +.406 ± .190. Price gains .13708 ± .00784 G and .14949 ± .00907 C. Absolute savings +.303 ± .179 and +.029 ± .182 are less precise.
retry: Check C11 gain time split on new propagation. Transfer 128 radial coefficients with an independent target metric at 64. No finite-size conclusion.
outcome: helped
evidence: own sampling
evaluator: Native float64 at 4f0cce6663e03f9fbd5e8fedc8d8fbb0ef03fbb6 and resumed 89e0a949853c2f24cf984f4798b5ac6db199e477. Research-stable bcf4ff03 and upstream 83528b6f. No QMBL scoring row.
artifacts: https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/README.md
branch: codex/heg-dilation33
commit: 05ecf7c7b858751c777d5cd610466705bbd211f9
pr: none
---

[Research report](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/README.md) · [Commands](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/replay.md) · [Compact estimates](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/direct.json) · [Library method](../library/formulas/projected-shape-triangles.md).

| Attempt | Evidence | Outcome |
|---|---|---|
| [Geometry](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/geometry.json) | Integer and float64 checks | 263 and 294 bins at 64 and 128. Sorted radial shapes may merge orientations |
| [Fit G](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/shapeG.json) and [C](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/shapeC.json) | Training on two independent Response force sets | Model predictions .136 and .158 |
| [Screen](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/screen_shape.json) | Earlier long Shared banks | .12570 ± .00829 G and .13420 ± .01089 C, at least .9866 relative ESS |
| [Batch 1](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/batch1/timing.json) | Fresh sampling | Gap +.442 ± .272. C11 mean B +16.19 ± 4.61 and gain by start flagged. C10 raw gain and weak0 time flags |
| [Stopped](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/stop.txt) | Second controls and C11 completed | C11 B −1.61 ± 6.75. G10 missed absolute tolerance on a term of order 1e10 |
| [Resumed](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/batch2/timing.json) | Same G10 seed, remaining fresh G11 and C10 | Gap +.369. G10 energy by start flagged. Count C11 and all controls once |
| [Follow-up](https://github.com/jjoshua2/open-problems/blob/05ecf7c7b858751c777d5cd610466705bbd211f9/research/heg-periodic-fields/shape33/divergence.json) | Signed derivatives | Two fluid rows failed strict .001 divergence. Largest weighted original discrepancy below 1e-9 µHa/e |

C11 early minus late price gain +.0562 ± .0137 with .0242 block error. The measured change in the gap by price is +.0124 ± .0120. Do not read the change of independent absolute estimates as a paired effect. No record or phase claim.
