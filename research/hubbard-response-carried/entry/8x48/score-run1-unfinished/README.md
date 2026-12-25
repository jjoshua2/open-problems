Unfinished official run of the 8x48 state (`score`, seed 4417093), paused on 2026-12-25 at 59,392 of 131,072 samples (block 29, 175 minutes). Last printed value: -0.681297 ± 0.000040 per site at 57,344 samples. Not a result yet.

- `offck_176a.pkl` is the checkpoint of `../../../score_resume.py`. Put it in the working folder's `r/` and run `off.sh <package> 4417093 176a`; it needs the same library versions (netket 3.22.4, jax 0.8.3, numpy 2.5.3) and verifier commit 2e8ae3d of github.com/jjoshua2/verifier.
- The package of this run is `../state.npz` with the code of #220 (`research/hubbard-response-long/entry/8x48-gpu`, commit da59803c). The `fast_host.cpp` one folder up gives the same values but is about 4 times slower on the verifier's blocks of 8,192 configurations, because a block can start in the middle of a parent.
- Second run, not started: `--second`, seed 9062231.
