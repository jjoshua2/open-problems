# 128e connected disjoint-bond profiles: partial checkpoint (2026-12-24 00:51 ET)

No 128e connected profile (banks/dconnL*.npz) is finished yet.

The eight decay_conn.py jobs left running on Dec 23 were killed by a box-wide out-of-memory event at about 00:20 ET on Dec 24, before writing any output (decay_conn.py writes its .npz only at the end). They were restarted with run_ckpt.py, which does the same computation as decay_conn.py but saves the per-chain accumulators after every chain (ck_<key>.npz, field `done` = number of completed chains out of 12). supervise.sh restarts killed jobs from these checkpoints, at most 4 at a time.

Progress at checkpoint time (chains done / 12): LPM30_0 7, LPM31_0 8, LPM32_0 7, LPM33_0 8; Lstripe30_0..Lstripe33_0 0 (queued behind the PM jobs).
Each chain takes about 3-5 minutes of wall time under the current box load.

Resume: copy ck_*.npz to /workspace/o04_conn_ckpt/ and run supervise.sh (or run_ckpt.py <key>), from research/heg-periodic-fields with PYTHONPATH=o04:competition:lowq:spinfit:spectra:joint:response:exchange:lattice. When all eight banks/dconnL*.npz exist, run decay_analyse.py and summary.py and update README.md.
