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

Our own full runs with a patched copy of the verifier (v1.14.3 with the burn-in fix, resumable), 131,072 samples each, **both with the first sampler**, so not independent pairs. QMBL has measured none of these states. The folder is called `runs/official/` for historical reasons:

| cell | seed 1 | seed 2 | average |
|---|---|---|---|
| 120+120 | -0.641341(25), pass | -0.641330(26), warn: tails | **-0.641335(18)** |
| 118+118 | -0.672457(25), pass | -0.672385(30), warn: tails | **-0.672428(19)** |
| 116+116 (`U116`) | -0.701377(52), stopped by us at 40,960 samples | | level with the listed value, trained further |

`write_entry.py` made the entry texts from these files.

## Research pair of 118+118 (2026-12-30)

`verify.py pair` of research-stable 2.7.2, both samplers, unchanged state (`runs/research-pair-118`): **-0.672382(19)** per site, passed. First sampler -0.672389(27), second -0.672375(26), 0.4 standard errors apart. The listed value is -0.672148(52). Both runs warn about tails and modes. This is the first independent pair here. The older runs in `runs/official` used a patched verifier and the first sampler twice.

## Research pair of 120+120 (2026-12-30)

`verify.py pair` of research 2.9.1 with saved progress (verifier c33ce403), both samplers, unchanged state (`runs/research-pair-120`): **-0.641338(18)** per site, passed. First sampler -0.641349(26), second -0.641328(25), 0.6 standard errors apart. The listed value is -0.640529(49), 0.00081 higher. Both runs warn about tails and modes. It took 5.5 hours on four CPU cores.

## Sum over three stripe positions (2026-12-30)

Psi(x) = psi(x) + sqrt(2) psi(T_1 x) + psi(T_2 x), no new parameters. On 8,192 samples of the parent the sum is lower by 0.000288(59) per site on 118+118 and by 0.000217(55) on 116+116 (`Y116`), projection estimator (`runs/three-positions-118`, `runs/three-positions-116`). These are screens. The packages are `entry/16x16_118_three-positions` and `entry/16x16_116_three-positions`. The research pair of 118+118 (`run118s.sh`) is not finished.
