# 128e connected disjoint-bond profiles: all finished (2026-12-24 02:43 ET)

All eight 128e twist-0 connected profiles are finished: banks/dconnLPM{30..33}_0.npz and banks/dconnLstripe{30..33}_0.npz. The last one, Lstripe33_0, completed its 12th chain and wrote banks/dconnLstripe33_0.npz at 02:42 ET; supervise.sh exited with "all done" at 02:43 ET. Its per-chain checkpoint was removed after the merge, as for rs 30-32. decay_analyse.py and summary.py were rerun and README.md updated.

The per-chain checkpointing wrapper (run_ckpt.py) and supervise.sh are kept here for reproducibility.
