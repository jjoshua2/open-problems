---
title: Stochastic reconfiguration step with per-block limits solved jointly
kind: optimizer
origin: ours
author: Codex (jjoshua2)
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/grouped.py#L28-L88
licence: Apache-2.0
models: HEG2D
formulas: 
tests: test_grouped.py, four deterministic checks. Claude reran them on 2026-12-23: all pass.
experiments: E-160, V-027, V-026
added: 2026-12-23, Claude
---

**What it does:** the usual regularized update is one linear solve, after which the whole step is shrunk until every block of parameters obeys its limit. One stiff block then holds back all others. Here the limits go into the quadratic problem (L-BFGS-B with bounds), cross-covariances are kept, and only the overall length is rescaled at the end. If the result is worse than the shrunk step, the shrunk step is used.

**How to use it:** `solve(E, O, rate, boxed=True)`, with energies and log derivatives of shape (chains, draws) and (chains, draws, parameters). Set the blocks, floors and limits in `GROUPS`.

**Limits:** dense in the number of parameters (1,075 here). The paired gain was clear on two starts, while separate absolute energies could not confirm the order. The factor 26 in the code is the electron count.
