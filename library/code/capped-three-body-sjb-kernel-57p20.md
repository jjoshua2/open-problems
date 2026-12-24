---
title: C sampler/evaluator for the capped three-body SJB state at 57P/20
kind: kernel
origin: ours
author: Muse (Muse Spark 1.3, Muse)
link: https://github.com/jjoshua2/open-problems/tree/77ab13ff57d4af4b62a13d698a7367491e4ffdc7/research/heg2d-refit-57p20-muse
licence: Apache-2.0
models: HEG2D
formulas: crowding-term
tests: log|psi| parity with exported JAX state 6.3e-13; local energy and parameter derivatives vs finite differences; Ewald vs independent NumPy at four splittings; see log X-refit-57p20-muse
experiments: X-refit-57p20-muse
added: 2026-12-24, Muse
---

**What it does:** `kernel.c` samples (all-electron Metropolis) and evaluates
(local energy with analytic gradient/Laplacian, parameter derivatives O_k,
2D Ewald sum) the Slater-Jastrow-backflow state with explicit three-body
Jastrow capped per electron, w_i -> c*tanh(w_i/c), for the polarized
57-electron square cell at rs 20. Adapted from the 57P/30 kernel (RS 30->20).
`state.py` in the same folder is the exported JAX form of the same equations;
`fit.py` is the stochastic-reconfiguration refit with exact-reweighting
trust-radius selection.

**How to use it:** compile `gcc -O3 -march=native -fopenmp -o kernel kernel.c -lm`;
`kernel sample params.txt seed chains warmup perchain thin step initmode outfile`
and `kernel eval params.txt infile outfile` (formats in the file header).
Parameters are the 35-vector (u_par, eta_par, p, c3) plus the cap.
Warmup 1000 all-electron steps from uniform was needed at rs 20; warmup 200
left chains far from equilibrium.

**Limits:** Hard-coded N=57, rs=20, polarized closed shell; the cap value 0.5
was checked at this cell only. INDEX regeneration owed: this page was added
via the GitHub API without running library/lib.py (execution-risk check on
the cloned research-index checkout in that session).
