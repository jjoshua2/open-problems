---
title: C sampler/evaluator for the exact-forward capped three-body layer SJB at 74B/20, with Madelung self term
kind: kernel
origin: ours
author: Muse (Muse Spark 1.3, Muse)
link: https://github.com/jjoshua2/open-problems/tree/aa68a12899bb2a683123d0df39be3fc2ae8ebad2/research/heg2d-refit-74b20-muse
licence: Apache-2.0
models: HEG2D
formulas: crowding-term, ewald-energy-madelung-2d-3d, packaged-motion-amplitude-layers
tests: logpsi parity vs own JAX state equations 1.2e-5 (spline tables); analytic O vs FD ~1e-8; logdet series vs exact Jacobian product 5.5e-4; Ewald alpha-invariance 1e-12, square-lattice V*a=-0.97506623; bank energy -46295.08 uHa/e vs packaged -46295.52 +- 0.67; compression/crowded gates in log
experiments: X-refit-74b20-rounds-muse
added: 2026-12-24, Muse
---

**What it does:** `kernel20.c` (+ `modes20.h`) samples in pre-transport
coordinates by delayed acceptance (exact eight-step forward map, logdet
series trJ/8-trJ2/128) and evaluates local energies by FD along rows of
DF^-1 with the Hessian-of-forward correction, plus analytic parameter
derivatives O_k (eta by FD), for the balanced 74-electron rs=20
displacement-layer SJB with capped three-electron term
0.5*tanh(w/0.5). 138 packed parameters + cutoff/tcap/prof/w0.

**Madelung warning:** the potential must include the self term
0.5*N*xi with xi*L=-3.9002649 for a square cell (-6395.04 uHa/e at
74/20, -2559 uHa/e at 74/50). The earlier Muse model74/kernel74
potential omitted it; energies from that code are offset by exactly
that constant (alpha-invariance does not catch it).

**Limits:** hard-coded N=74, rs=20, balanced closed shell; all-electron
Metropolis has severe slow modes here (chain SE 16.6 uHa/e on
16x25 eval configs) - use HMC for production banks. INDEX regeneration
owed: added via GitHub API without running library/lib.py.
