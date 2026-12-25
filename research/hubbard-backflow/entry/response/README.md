# Two-body response on the 12x12 stripe states

`Psi(x) = J(x) Pf[R F R^T] (c0 + sum_k c_k f_k(x))` with 1/6 holes. The state under the bracket is the unpaired stripe `s12b_U10`, written as a Pfaffian (`conv.py`; same amplitudes and local energies to 1e-12).
Engine and tools come from `research/hubbard-paired-response` on branch `claude/project-thread-zi246i` (commit 2d30a2f), `fit.py` and `lfit.py` from `research/hubbard-response` (0bc001e9).

    python3 conv.py s12b_U10.npz p10.npz
    python3 pfeat.py p10.npz f10.npz 64 128 60 22        # 8,192 samples of the stripe
    python3 fitscan.py f10.npz                           # held-out gains
    python3 pfitsave.py p10.npz r10.npz 0.3 f10.npz      # first fit, 198 coefficients
    python3 pfeat2.py r10.npz g10.npz 40 128 30 33       # 5,120 samples of the corrected state
    python3 prefit.py r10.npz g10.npz q10.npz 'ch=NM,iso=False' 0.3      # second fit, 326 coefficients
    python3 make.py q10.npz square_144_P_60_10 12 12     # files for the verifier

Own sampling, energies per site: held-out gain of the first fit 0.0025(1) at U = 10 and 0.0026(4) at U = 15, then -0.76465(16) and -0.66879(25) sampled directly. The second fit gains 0.0005(1) and 0.0001(1) on held-out chains.
An amplitude costs about a quarter of that with the local-energy factor.

Official verifier (v1.14.3, seed 1), U = 10, second fit: **-0.765174(79)** from 32,768 samples in 1.15 hours, qualified, warnings for tails and modes. Forecast: -0.7651(2).
