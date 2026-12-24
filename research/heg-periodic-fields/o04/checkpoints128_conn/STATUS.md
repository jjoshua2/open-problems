# 128e connected disjoint-bond profiles: checkpoint (2026-12-24 02:19 ET)

Finished: the four 128e twist-0 PM connected profiles and three of the four stripe profiles, banks/dconnLPM{30..33}_0.npz and banks/dconnLstripe{30,31,32}_0.npz.
Not finished: banks/dconnLstripe33_0.npz.

Progress at 02:18 ET: Lstripe33_0 6 of 12 chains. It and supervise.sh were left running; per-chain checkpoint ck_Lstripe33_0.npz (field done = completed chains).

Resume: copy ck_Lstripe33_0.npz to /workspace/o04_conn_ckpt/ (only if newer than the one there) and run supervise.sh from /workspace/o04_conn_ckpt, or run_ckpt.py Lstripe33_0 from research/heg-periodic-fields with PYTHONPATH=o04:competition:lowq:spinfit:spectra:joint:response:exchange:lattice. When banks/dconnLstripe33_0.npz exists, rerun decay_analyse.py and summary.py and update README.md.
