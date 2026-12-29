# 16x16 Hubbard with few holes

U = 8, no t', periodic. Energies per site. The code is `research/hubbard-response-carried` of branch `claude-joint-size-fit-20261224` (81daa5c), unchanged; copy these files into it.

| cell | listed (VAFQMC) | carried, no training on 16x16 | trained on 16x16, fresh starts |
|---|---|---|---|
| 120+120 (1/16 holes) | -0.640529(49) | -0.63986(37) from 6x16 at 1/12 holes, **-0.64131(27)** from 8x16 at 1/16 | **-0.641571(102)** |
| 118+118 (0.078) | -0.672148(52) | -0.67205(29) from 6x16 at 1/12 | -0.67231(12) (`U118`); second try from a blend, -0.67232(11) (`W118`); third from their average with twice the samples per step (`B118`), -0.672381(79) |
| 116+116 (0.094) | -0.701353(32) | -0.70053(36) from 6x16 at 1/12, -0.70131(18) from 8x16 at 3/32 | -0.701551(99) |

- **The small cell needs the same share of holes.** 40 steps on 8x16 with 60+60 electrons took half an hour and gained as much on 16x16 as all training there.
- `mix.py`: a state between two hole densities, from a run and the run that was started from it. `avg2.py`: the average of two runs with a common beginning.
- `q16.sh` to `q24.sh`: the exact commands. `starts4.py`: chains from crowded configurations after 40 random hops.
- `entry/16x16_*/`: packages for the verifier. `entry/gpu-tests/`: JAX against C++, on a CPU.

**116+116:** an 8x16 cell with 58+58 electrons, the same share of holes, gives -0.70131(18) on 16x16 without training there (`V58`) and -0.701551(99) after 14 steps (`U116`). **118+118:** `B118` has -0.672381(79) from fresh starts.

Official runs (`runs/official/`): 120+120, seed 1: -0.641341(25), all tests pass. The others follow.
