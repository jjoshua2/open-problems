---
title: mVMC: many-variable variational Monte Carlo
kind: sampler
origin: other
author: ISSP, University of Tokyo
link: https://github.com/issp-center-dev/mVMC
licence: GPL-3.0
models: Hubbard, Heisenberg, J1J2
formulas:
tests: not looked at
experiments: E-130
added: 2026-12-23, Claude
---

**What it does:** a C code for pair-product (antisymmetrised geminal) states with Gutzwiller, Jastrow and doublon-holon factors, symmetry projection and stochastic reconfiguration. 17 best variational rows use it: 13 Heisenberg (mostly pyrochlore) and 4 Hubbard.

**How to use it:** run it as a separate program to get a strong CPU baseline. Its ingredients are the same as in our stripe and pair states, so it is a fair independent check of our optimiser on small Hubbard cells.

**Limits:**
- GPL: don't copy its source into our Apache-licensed files. Running it is fine.
- Models: Hubbard, Heisenberg and Kondo type. Whether it can enforce the t-J constraint was not checked.
- No commit is pinned here, because the page opened did not show one.
