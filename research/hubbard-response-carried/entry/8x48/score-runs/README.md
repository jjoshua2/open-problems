Three full runs of the 8x48 state by us with a patched scorer (QMBL v1.14.3 with the burn-in fix of verifier PR #4, saving after every block). a and c use the first sampler, b the second. QMBL has not measured this state. The package is `../state.npz` with the code of #220 (`research/hubbard-response-long/entry/8x48-gpu`, commit da59803c), the verifier is commit 2e8ae3d of github.com/jjoshua2/verifier, run through `../../../score_resume.py`.

| run | seed | energy per site | status |
|---|---|---|---|
| a, `score` | 4417093 | -0.681335 ± 0.000021 | **not qualified:** thermalisation, Geweke z +3.70 |
| b, `score --second` | 9062231 | -0.681298 ± 0.000023 | qualified, modes: warn (11 chains wander, same energy, `modes.py`) |
| c, `score` | 5513087 | -0.681330 ± 0.000022 | qualified, modes: warn (1 of 64 chains) |

`trend.py` compares early and late parts of a run.
