---
title: CPU trainer and state for repeated backflow in the 2D electron gas
kind: wavefunction
origin: ours
author: Claude
link: https://github.com/jjoshua2/open-problems/tree/ae8247b5f002d4ed8dc7e015114fd2044fb9cc85/qmbl-heg2d-iterated-backflow/square_58_P_29_29_5
licence: Apache-2.0
models: HEG2D
formulas: iterated-backflow-with-three-electron-features
tests: local energy equal to the official verifier to 1e-13; all physics gates pass (log of N-09)
experiments:
added: 2026-12-23, Claude
---

**What it does:** `state.py` is the state for the verifier. `train/model.py` has the same state with a fast hand-written Laplacian, `train/vmc.py` optimizes it by stochastic reconfiguration on 4 CPU cores with resumable saves, `train/pocket.py` and `train/crowd.py` look for chains that get stuck or gain weight in crowded places, and `train/score_fast.py` runs the verifier's own sampler and gates with the fast local energy.

**How to use it:** train the plain state first (`--keys classic`, about 45 steps), then start the full one from it:

```bash
python vmc.py r3 --cfg '{"layers":3,"K":10,"npw":6}' --init classic.npz --useavg 0 --nw 2048 --iters 100 --pool 256 --push 1 \
  --floor .2 --newscale .3 --dtau 0.7 --decay 200 --mu 0 --lam 3e-2 --clip .2
```

Another closed shell or density needs `make_cfg(nup, ndn, rs)` and an instance file.

**Limits:**
- Keep `--mu 0`, `--dtau` below 1, `--lam` at 2e-2 or more and `--floor .2`. With weaker damping the numbers grow along directions that change nothing, sharp switches appear, and the state gets traps.
- Never average parameters over steps: the products of weights drift, and the average is a different, bad state.
- Always run `pocket.py` and `crowd.py` before a full check. They test the last training step, while `export.py avg` writes the average: use the versions in `research/heg2d-triangular/train` of branch claude-q19-ising-20261223, which test the average.
- Paths to the verifier are written into the scripts.

**Any density and the extended state (2026-12-24):** folder `qmbl-heg2d-iterated-backflow/train/` of branch `claude-n09-heg2d-58-rs5-20261223`. `transfer.py` carries weights to another rs. `screen.py` says which kind of extra term would lower the energy before anyone writes its Laplacian. `newt.py` takes averaged Gauss-Newton steps, better than plain reconfiguration when sampling noise is the limit (high density). `lapx.py` adds momentum-dependent orbitals and pair excitations. Results: log of X-iterated-backflow-58-rs1-10.
