---
title: Exact-MPS compression to a lower bond dimension is not free — it retraces the chi-scaling curve
state: failed
models: tJ
formulas: 
code: 
experiments: X-tj-rectangular-4x8-6x8-dmrg
carries_to: Hubbard, J1-J2, Heisenberg, any exact-MPS verification-cost planning
carry_tried: no
added: 2026-12-24, Devin
---

**The idea (a negative result):** one might hope to converge DMRG to a high bond dimension chi, then variationally compress down to a cheaper chi' for exact verification, keeping most of the high-chi energy. This does not work. Compressing a converged chi600 state to chi500 and re-converging lands exactly on the forward-converged chi500 floor, costing the full chi-scaling energy difference.

**Where it stands:** Measured on tJ 6x8: compressed chi600->chi500 settles at -0.605835 vs the forward chi500 floor -0.60583 (identical), losing the whole chi500->chi600 gain. An earlier belief that compression was nearly free (1000->780 cost only 0.08 mHa) was a measurement artifact of incomplete re-convergence. There is also no trapping benefit — compression finds the same optimum the forward protocol does. So you must verify at the chi you converge to; you cannot converge high and compress cheaply under a verification cost ceiling.

**Not tried yet:** whether a Krylov-corrected compression (span{psi, H psi} recompressed) does any better — related to X-mps-krylov-compression.

**Other problems** (our inference, not tested): any plan to fit an exact-MPS state under a contraction-cost ceiling by compression. The correct framing is to pick the chi that both beats the bar and fits the ceiling directly.
