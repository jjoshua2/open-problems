# 114 electrons, 2D square cell, rs 30: Gaussian-crowding state

**The entry in [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) should switch to this weight file, and its stated energy should be corrected.** The official verifier can't read the `.json` checkpoint that #141 points to, so it stops before measuring. This folder has the same state with an `.npz` checkpoint, which loads. The state itself is unchanged.

Evidence kind: our own sampling, plus a very short run of the official verifier's code. Nothing here is an official result.

## Results

| Check | Result |
|---|---|
| Energy, two new independent runs | **−31893.57 ± 0.42 µHa/e** (−31892.88 ± 0.54 and −31894.26 ± 0.63) |
| Energy stated in #141 | −31896.05 ± 2.42 µHa/e, from 512 samples |
| Kinetic check | −3.87 ± 3.31 µHa/e |
| Weights against the reference C++ code | log\|psi\| within 5.1e-11, gradients within 8.7e-8 of values up to 1,586, all signs equal |
| `op_verify.py logpsi-check` | pass, on 64 configurations with reference values from the C++ code |
| Verifier's physics gates | all 9 pass, on 64 samples. That is too few for the statistical gates, so the card's status is fail (R-hat) |
| Mixing at the full official length | R-hat 1.034 and 1.023 for the two samplers: a warning, which still qualifies |
| Full verifier measurement | **not done** |

The new energy is about 2.5 µHa/e higher than the stated one, within the stated error bar. It is 3.1 higher than the −31896.70 ± 1.47 in the original notes, which is 2.0 standard errors. The state is still about 247 µHa/e below the listed value to beat, −31646.5.

### Mixing

`checks/full_budget_mixing.py` repeats the verifier's sampling with the C++ code and applies the verifier's own `stats.diagnose`. Both columns use 32 chains, where the official runs use 128. The second column has a burn-in of 20,000 moves instead of 259,920.

| Samples per chain | R-hat, moves of all electrons (first measurement) | R-hat, moves of one electron (second measurement) |
|---:|---:|---:|
| 64 | 1.221, fail | 1.098, fail |
| 128 | 1.115, fail | 1.091, fail |
| 256 | 1.074, fail | 1.044, warning |
| 512 (official) | 1.034, warning | 1.023, warning |

So a short verifier run will fail this gate even though the full one should not.

## What was not done

- **A full verifier measurement.** It needs a GPU.
- **GPU memory was not tested.** The verifier's continuity gate evaluates 4,096 configurations at once, which needs a 23 GB block for this state. That ran out of memory on the 15 GB machine used here, so the reduced run splits it into batches. `--chunk-size` limits only the local-energy batches.
- **The gain over other 114-electron states was not re-measured.**

## Files

- `state.py`, `checkpoint.npz`: the state. SHA-256 of the checkpoint: `8ae54c8200cdacbd718f6b55dddb7a7a0cdf430e6a494fd6372c48570a295847`.
- `entry/`: `metadata.yaml`, `README.md` and `log.txt`, ready for the entry folder. The metadata passes the leaderboard's metadata schema and pins the commit that holds the code, so keep this branch.
- `results/`: output of every check.
- `checks/`: the scripts.

## Reproducing

```bash
cd checks
bash prepare.sh /tmp/work                # fetches the pinned state, builds the C++ sampler (about 3 minutes)
export WORK=/tmp/work
python compare_states.py configs.npz     # weights, and the input for logpsi-check
for i in 1 2; do python long_run.py 74311400$i z$i.npy; done
python kinetic.py long_runs.json z?.npy
python full_budget_mixing.py VERIFIER all 743127000 32 2280 512 0.94 all.npz
python full_budget_mixing.py VERIFIER one 743128000 32 20000 512 12.3 one.npz
python full_budget_mixing.py VERIFIER judge all.json all.npz
python reduced_score.py VERIFIER .. INSTANCE.json 7431 card.json
```

`VERIFIER` is a checkout of the [verifier](https://github.com/quantum-many-body-leaderboard/verifier) with its `requirements.txt` installed. `INSTANCE.json` is the leaderboard's instance record for `HEG2D/square_114_P_57_57_30`.
