# C-01 90e final wrap-up (block 135), 2026-12-24 ~03:45 ET

- `../snap_c01_135/`: snapshot of `w90_base_cont` at block 135 (the supervisor stopped itself at 135 at 03:10 ET; limit not raised).
- `../base_cont_diag_135.txt`: block-135 diagnostics (`diag135.sh`).
- `plateau_120_135.npz`: blocks 120-135 (1-based) of the baseline continuation, 16 x 32 samples.
- `plateau_ordered.npz`, `order_map.json`: the same samples reordered so that a prefix spreads over blocks and chains (`make_order.py`).
- `e_plateau.w0.jsonl`: `energy90.py plateau_ordered.npz e_plateau 0 1 stack,frozen_half` output (single process, nice 19). `b` is the index into the ordered file; map it with `order_map.json`. Scoring was still running when this was committed.
- `analyze_final.py`, `energy_final_analysis.txt`: baseline energy, kinetic balance, and paired reweighted energies of the stacked 3-body state (`stack`) and `frozen_half`.
