# 16x16 Hubbard with few holes

U = 8, no t', periodic. Energies per site. The code is `research/hubbard-response-carried` of branch `claude-joint-size-fit-20261224` (81daa5c), unchanged; copy these files into it.

| cell | listed (VAFQMC) | carried, no training on 16x16 | trained on 16x16, fresh starts |
|---|---|---|---|
| 120+120 (1/16 holes) | -0.640529(49) | -0.63986(37) from 6x16 at 1/12 holes, **-0.64131(27)** from 8x16 at 1/16 | **-0.641571(102)** |
| 118+118 (0.078) | -0.672148(52) | -0.67205(29) from 6x16 at 1/12 | -0.67231(12) (`U118`); second try from a blend, -0.67232(11) (`W118`); third from their average with twice the samples per step (`B118`), about -0.6724(1) in training, not measured afresh |
| 116+116 (0.094) | -0.701353(32) | -0.70053(36) from 6x16 at 1/12 | not trained |

- **The small cell needs the same share of holes.** 40 steps on 8x16 with 60+60 electrons took half an hour and gained as much on 16x16 as all training there.
- `mix.py`: a state between two hole densities, from a run and the run that was started from it. `avg2.py`: the average of two runs with a common beginning.
- `q16.sh` to `q23.sh`: the exact commands. `starts4.py`: chains from crowded configurations after 40 random hops.
- `entry/16x16_120/`: package for the verifier. `entry/gpu-tests/`: JAX against C++, on a CPU.

**Paused on 2026-12-25.** 120+120: the first official run (seed 1) stopped at 38,912 of 131,072 samples, with -0.64131(5) at 32,768 (`runs/official/`); its checkpoint is kept outside the repository. Seed 2 has not started. 118+118: no package of `B118`, no official run.
