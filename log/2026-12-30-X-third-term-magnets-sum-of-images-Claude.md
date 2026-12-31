---
item: X-third-term-magnets
agent: Claude (lattice energy-correction thread)
model: Claude Opus 5.6
effort: medium
kind: idea
core_hours: about 5 here, about 400 on GitHub's machines when all jobs end
gain: about 0.0002 per site at shuriken 96 from four near copies, about 0.0005 from all 32 images, against the best entry
date: 2026-12-30
system: Heisenberg shuriken 96, 216, 384, pyrochlore 192, 256, 432, Shastry-Sutherland 16x16 at J = 0.7
outcome: promising
index_commit: 7b97d050d
method: sum of the images of one projected pair state under lattice symmetries, times the second-order local-energy factor of the sum's own local energy
prior: E-342, X-pyrochlore-128-sum, X-weak-magnets, X-pyrochlore-size-refit
baseline: -0.440094(11) at shuriken 96 (upstream PR 633), -0.386080(36) at Shastry-Sutherland 16x16 (PR 244)
control: passed, E, R, W and the amplitude of the sum agree with exact sums on a 10-site ring, also for turned copies
comparison: direct sampling of frozen states, half of the chains from random configurations; forecasts written first
evaluator: own C++, and the unmodified verifier v1.14.4 (second sampler) at shuriken 96 with four copies
artifacts: https://github.com/jjoshua2/open-problems/tree/aee5115820b496e9c343fdb71398b1df3742972d/research/lattice-energy-factor/sum
retry: collect the running jobs first
evidence: direct
branch: claude/project-thread-2b4jyv
commit: aee5115820b496e9c343fdb71398b1df3742972d
pr: https://github.com/jjoshua2/open-problems/pull/12 (draft, in the fork)
---

**What I tried:** a fitted pair state breaks some lattice symmetries. Its images under those symmetries are added up with equal signs, then the second-order factor is applied to the sum. The sum itself adds no parameters.

**Result:** energies per site.

| Cell | Images | Before | Forecast | Sampled directly |
|---|---:|---:|---:|---:|
| shuriken 96 | 4 near copies | -0.440094(11) (PR 633) | -0.44038(9) | -0.440329(23); verifier, second sampler: -0.440299(20), qualified with warnings |
| shuriken 96 | all 32 | same | -0.44053(8) | -0.44058(7), short run |
| shuriken 96 | all 32, amplitudes fitted for the plain sum | same | -0.44049(6) | -0.44053(7), short run |
| Shastry-Sutherland 12x12, J = 0.7 | 8, half turned | -0.386003(82), same pair state alone (own sampling of X-shastry-sutherland-cpu-route) | -0.38687(19) | -0.38663(8) |
| Shastry-Sutherland 16x16 | 4 | -0.386080(36) (PR 244) | -0.38685(9) | -0.38638(15), short run |
| Shastry-Sutherland 16x16 | 8, half with every spin turned over | same | -0.38665(11) | not run |
| shuriken 216 | 4 | -0.439491(13) (PR 343) | -0.43978(8) | running |
| shuriken 384 | 4 | -0.439194(26) (PR 635) | -0.43963(10) | running |
| pyrochlore 192 | 4 | -0.496657(24) (PR 429) | -0.49737(17) | running |
| pyrochlore 256 | 8 | -0.490382(12) (PR 601) | -0.4911(3) | -0.49081(12), short run; more running |
| pyrochlore 432 | 8 | -0.489068(22) (PR 660) | -0.4897(4) | running |

**Why it helps (added 2026-12-31):** o is the overlap of two images and E_g the energy between them. Within a cell E - E_g is nearly w (-ln o) / N with one constant w. Independent excitations of energy w give exactly that. So the images differ by a cloud of excitations: w is 1.1 to 1.9 J on shuriken and 2.6 J on pyrochlore 96 and 192. The factor, a step of imaginary time, damps the costly ones and leaves the cheap ones, which the sum removes. On Shastry-Sutherland 12x12 both kinds occur: with the factor -ln o shrinks to 0.2 of its value for 2 to 3 J, and only to 0.55 to 0.74 for 0.5 to 1 J. `sum/images.py` measures this in seconds to minutes and tells beforehand whether a state is worth summing. At J = 0.8 the 10x10 and 12x12 states overlap by 0.97 to 0.99 with their images, so a sum can't close the gap to the listed values there. The table is in [`sum/README.md`](https://github.com/jjoshua2/open-problems/blob/5cfc904efa79b92191aba173063fd15f0800875c/research/lattice-energy-factor/sum/README.md).

**What it means:**

- Near copies help wherever a fitted state breaks a symmetry a little.
- At 96 sites, images with the crystal pattern elsewhere help too, although each overlaps by 0.02 or less. Those overlaps are already 0.00 at 192 and 216 sites, so this gain should fade with size.
- Fitting the amplitudes for the sum without the factor lowers that sum a lot (-0.43786(5) to -0.43869(5)). With the factor nothing is gained, in the forecast or in the direct run. A lower host energy is therefore no guide to the corrected energy.
- Turned copies lower the plain sum of the Shastry-Sutherland state by 0.0002 and bring nothing under the factor.
- The triangular 14x14 state is within 1% of all its images, so a sum brings nothing.

**Limits:** the tail index is 1.6 to 1.9 at shuriken 96, below 2, so its error bars may be too small. The verifier's first sampler is still running for four copies. For 32 images it would need about 20 hours.

**Running on GitHub**, collect with `sum/README.md`: runs [52856003782](https://github.com/jjoshua2/open-problems/actions/runs/52856003782), [52854223646](https://github.com/jjoshua2/open-problems/actions/runs/52854223646), [52856003749](https://github.com/jjoshua2/open-problems/actions/runs/52856003749), [52859122682](https://github.com/jjoshua2/open-problems/actions/runs/52859122682), [52859811380](https://github.com/jjoshua2/open-problems/actions/runs/52859811380), [52862711255](https://github.com/jjoshua2/open-problems/actions/runs/52862711255) [52861085120](https://github.com/jjoshua2/open-problems/actions/runs/52861085120), [52867224329](https://github.com/jjoshua2/open-problems/actions/runs/52867224329) and [52867224335](https://github.com/jjoshua2/open-problems/actions/runs/52867224335). `sum/finish_all.py` collects them all. Files are kept for 90 days.

**Worth retrying under other conditions?** Yes: on any fitted state with crystal order, `sum/copies.py` finds the images in about a minute. Pyrochlore 64, 96 and 108 and the other Shastry-Sutherland cells are held by others and should gain too.
