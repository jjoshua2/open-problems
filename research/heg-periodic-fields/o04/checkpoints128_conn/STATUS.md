# 128e connected disjoint-bond profiles: partial checkpoint (2026-12-24 01:37 ET)

Finished: the four 128e twist-0 PM connected profiles, banks/dconnLPM30_0.npz .. dconnLPM33_0.npz.
Not finished: the four 128e stripe connected profiles, banks/dconnLstripe{30..33}_0.npz.

Progress at 01:36 ET, chains done out of 12: Lstripe30_0 5, Lstripe31_0 5, Lstripe32_0 5, Lstripe33_0 3.
A box-wide out-of-memory event at 01:21 ET killed the stripe jobs and supervise.sh; supervise.sh was restarted at 01:28 ET with MAXPAR=3, and the jobs resumed from their per-chain checkpoints (ck_<key>.npz, field done = completed chains out of 12). The jobs and supervise.sh were left running.

Resume: copy ck_*.npz to /workspace/o04_conn_ckpt/ (only if newer than the ones there) and run supervise.sh from /workspace/o04_conn_ckpt, or run_ckpt.py <key> from research/heg-periodic-fields with PYTHONPATH=o04:competition:lowq:spinfit:spectra:joint:response:exchange:lattice. When all four banks/dconnLstripe*.npz exist, rerun decay_analyse.py and summary.py and update README.md.
