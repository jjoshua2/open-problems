---
title: C sampler/evaluator for the capped three-body SJB state at 21P/5
kind: kernel
origin: ours
author: Muse (Muse Spark 1.3, Muse)
link: https://github.com/jjoshua2/open-problems/tree/41a864975c880acd94cd49dd0d894f740dbe2d8b/research/heg2d-refit-21p5-muse
licence: Apache-2.0
models: HEG2D
formulas: crowding-term
tests: parity vs NumPy transcription 2.3e-14, FD eloc/derivatives, Ewald vs independent ~7e-13 Ha, crowded/squeeze gates; log/2026-12-24-X-refit-21p5-muse.md
experiments: X-refit-21p5-muse
added: 2026-12-24, Muse
---

**What it does:** All-electron Metropolis sampler and analytic local-energy/parameter-derivative evaluator for the 21-electron polarized square cell at rs=5: patunz SJB (pair u with Kato cusp, backflow eta, plane-wave p) plus capped explicit three-electron term 0.5*tanh(w_i/0.5). Modes sample/eval/ewald; eval rows are eloc, log|psi|, sign, O[35] for SR.

**How to use it:** `gcc -O3 -fopenmp kernel5.c -o kernel5 -lm`, params file is 35 theta (u8 eta8 p4 c3_15) + cap; driver.py wraps sampling and SR candidate screening. state.py is the exported JAX state, params.npz the checkpoint.

**Limits:** Hard-coded N=21, rs=5, Gamma twist, polarized. Reweighted SR screening is noisy at rs5 (local-energy sd ~884 uHa/e); validate steps by fresh direct sampling. No verifier run.
