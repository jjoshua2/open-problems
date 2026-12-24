# Full checks of the moved-node states at rs 80 and rs 70 (3D, 14 electrons)

Raw results for upstream #44 (rs 80) and #49 (rs 70). The states are in `qmbl-heg3d-q01-moved-nodes/`, unchanged. The write-up is `log/2026-12-24-X-submit-3d14-moved-nodes-Claude.md` on `research-index`.

- `score*_<seed>.json`, `.log`: the four full verifier runs (v1.14.3, 65,536 samples each). `entry*.json`: `combine`. `seeds.txt`: the seeds, drawn before the runs.
- `verifier-checkpoint.patch`: 17 added lines that save the sampler state after every block and resume from it (`HEG_CKPT`). Used for the rs 70 runs.
- `audit*.json` from `caudit.py`: squeezes, clusters and trapped starts. `crowd*.json` from `crowd3d.py`: 120 clumped starts, and a climb of log |psi| that looks for a hidden peak.
- `logpsi*.txt`, `configs*.npz` (from `ref.py`): `logpsi-check` against a NumPy evaluation.
- The scripts use fixed paths; edit them before a rerun.
