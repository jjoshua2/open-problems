Full official runs of the 8x48 state. The package is `../state.npz` with the code of #220 (`research/hubbard-response-long/entry/8x48-gpu`, commit da59803c), the verifier is commit 2e8ae3d of github.com/jjoshua2/verifier, run through `../../../score_resume.py`.

| run | seed | energy per site | status |
|---|---|---|---|
| a, `score` | 4417093 | -0.681335 ± 0.000021 | **not qualified:** thermalisation, Geweke z +3.70 |
| b, `score --second` | 9062231 | running | |
| c, `score` | 5513087 | planned before b had a result | |

`trend.py` compares early and late parts of a run.
