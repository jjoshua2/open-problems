---
item: X-heg-response33
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: refit
core_hours: 13.4
gain: 0.03377 +/- 0.00662 fluid and 0.30552 +/- 0.02237 crystal in µHa/e by paired gradient price
date: 2027-01-01
index_commit: f391a5cadf7221308ae11626d299aab361726a26
system: HEG2D polarized triangular research torus N128 rs33 twists 10 and 11
method: Refit pair and Bragg triangle Fourier amplitudes conditional on all three bounded angular layers of Shared
prior: Q-06, X-heg-cross-motion, X-heg-dilation33, X-heg-three128, X-heg-long33
baseline: Frozen Shared at b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba, G −29220.948 ± .118 C −29221.186 ± .107 µHa/e on long batches. Original Fourier optimization predates all three angular layers.
control: Both held-out screens passed. Fresh raw paired gains .02046 ± .01655 G and .31152 ± .02984 C. One first-batch G10 weak identity missed by 3.2 block errors, absent on repeat. All signed stencils passed at three widths.
comparison: New direct G −29220.868 ± .127 C −29221.547 ± .116, G minus C +.679 ± .171 µHa/e. Maximum block error .182. Single chain omissions +.639 to +.749. Both price gains exceed .02 and three chain and block errors.
retry: Match the new density response at 64 and radius 32. In the fluid test triangles away from the principal star. Keep fresh direct endpoints and both starts.
outcome: helped
evidence: own sampling
evaluator: Own native float64 code at 600f86616eea89a2f80d29d32936d3f023766702. Research-stable bcf4ff03 and upstream 83528b6f checked, no QMBL scoring instance for this torus.
artifacts: https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/README.md
branch: codex/heg-dilation33
commit: fd2b88eda69bc9341508aa7c2710e8f04dd641a3
pr: none
---

[Measurements](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/README.md), [registered decisions](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/plan.md), [replay and resources](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/replay.md), [pair attribution](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/parts.md). No leaderboard or thermodynamic phase claim. Research only.

| Attempt | Evidence | Result |
|---|---|---|
| [G](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/responseG.json) and [C](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/responseC.json) | Independent matched 1 and 2 forces, historical Shared metric | Joint log step SD .0304 G and .0820 C. Pair-only and triangle-only scores are training diagnostics |
| [Validation](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/screen.json) | Signed reweighting | Batch 3 gains .05268 ± .01646 and .35522 ± .04297. Long batches .04449 ± .00892 and .29014 ± .01618 |
| [Fresh 1](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/batch1/timing.json) | Direct, 32 chains plus controls | Gap +.657 ± .249, G10 weak1 −.003171 ± .000962 |
| [Fresh 2](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/batch2/timing.json) | Direct, 32 more chains plus controls | Gap +.701. G10 weak1 +.000756 ± .001102 |
| [Combined](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/direct.json) | Equal batch and final twist | Gap 10 +.451 ± .213, gap 11 +.907 ± .269. Separate absolute savings over prior long runs −.080 ± .173 G and +.361 ± .158 C |
| [Tails 1](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/tails1.json) and [2](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/tails2.json) | Signed endpoint stencils | Passed all 25 maximum-influence rows. C11 early minus late kinetic difference −9.18 ± 10.17 |
| [First replay](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/initial.txt) and [repair](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/parts.json) | Exploratory allocation | Compact half-chain split failed. Corrected, regenerated and compared. Beyond projected pairs .03548 ± .00513 G, .22344 ± .01504 C |

C Bragg power fell by .003314 ± .000023 while the trial improved. It remains strongly separated from G. G10 warnings and implementation interruptions documented in the research note. Costs include both analysis passes. See [formula](../library/formulas/pair-projected-gain.md) and [code](../library/code/conditional-density-response.md).
