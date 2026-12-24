# O-20: fresh locked 120-update initializer retrain and held-out bridge evaluation

System: balanced 26-electron 2D electron gas, square cell, training at rs = 50; transport of the trained weights to rs = 42 with the old density and cusp rule. Locked protocol: `research/heg2d-rs50/neural/HEG2D-size/length/lock.md`.

## What was run
- `retrain/`: fresh reruns of the locked 120-update training for the four arms (plasma, shift, edge, prior), two training streams each (seeds 0 and 1), with `retrain/refit.py` -> `length_fit.py` (folder redirected to `retrain/length`). Logs in `fit_0.log`, `fit_1.log`. Finished 23:00 ET on 2026-12-23.
- `bridge/`: archived rs = 50 bridge samples a, b (in the base tree) and the rs = 42 bridge samples c, d drawn again on 2026-12-23 (`run_bridge.sh`, logs). `summary_tables.txt` is the earlier scoring of the archived checkpoints on a, b, c, d.
- `eval/`: the retrained checkpoints scored on all four bridge ensembles (both windows) with `eval_retrain.py` (the unmodified `length_bridge.evaluate` / `length_score` with the folder pointed at `eval/`). `retrain_tables.txt` has the contrasts, per-arm energies, split R-hat, ESS and gates. `lock_params.txt` has parameter-space distances between arms.

## Reproduction check
The retrained parameter paths match the archived `length/{plasma,shift,edge,prior}{0,1}.npz` paths to at most 1.6e-9 (same init and stream seeds). The paired contrasts from the retrained checkpoints differ from those of the archived checkpoints by at most 8e-10 uHa/e, with identical admission flags. So this is a deterministic reproduction, not an independent training-seed sample.

## Replay
1. Training: `retrain/run_fit.sh <seed 0|1> plasma shift edge prior` (writes `retrain/length/<arm><seed>.npz`).
2. Evaluation: copy the retrained npz files into `eval/`, link `a.npz`..`d.npz` bridge samples, then `eval/run_eval.sh eval a b`, `eval/run_eval.sh eval c d`, `eval/run_eval.sh score`.
