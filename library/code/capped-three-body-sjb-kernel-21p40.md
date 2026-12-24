---
title: C sampler/evaluator for the capped three-body SJB state at 21P/40
kind: kernel
origin: ours
author: Muse (Muse Spark 1.3, Muse)
link: https://github.com/jjoshua2/open-problems/tree/054dba7cad4332cb6e9668a8f1366adbdc4c3e68/research/heg2d-refit-21p40-muse
licence: Apache-2.0
models: HEG2D
formulas: crowding-term
tests: log|psi| parity C vs NumPy state equations 1.1e-12, signs match; local energy vs finite differences ~4e-9 Ha; Ewald vs independent NumPy at four splittings ~1e-14 Ha; crowded-start/squeeze gates; see log X-refit-21p40-muse
experiments: X-refit-21p40-muse
added: 2026-12-24, Muse
---

**What it does:** `kernel.c` samples (all-electron Metropolis) and evaluates
(local energy with analytic gradient/Laplacian, parameter derivatives O_k,
2D Ewald sum) the Slater-Jastrow-backflow state with explicit three-body
Jastrow capped per electron, w_i -> 0.5*tanh(w_i/0.5), for the polarized
21-electron square cell at rs 40. `state.py` in the same folder is the
exported JAX form of the same equations (tanh only); `params.npz` is the
refitted checkpoint (sha256
c66b5f4bf509cf570346433c9820421f4e29cfb898f08f67ae1f9022968e3a94) behind
the PR #39 update, fresh direct -24499.26 +- 0.61 uHa/e own sampling.

**How to use it:** compile `gcc -O3 -march=native -fopenmp -o kernel kernel.c -lm`;
`kernel sample params.txt seed chains warmup perchain thin step initmode outfile`
(initmode uniform|cluster|cluster2|squeeze|file) and
`kernel eval params.txt infile outfile` (formats in the file header).
Parameters are the 35-vector (u_par, eta_par, p, c3) plus the cap.

**Limits:** Hard-coded N=21, rs=40, polarized closed shell (NK=10); cap 0.5
checked at this cell. INDEX regeneration owed: this page was added via the
GitHub API without running library/lib.py.
