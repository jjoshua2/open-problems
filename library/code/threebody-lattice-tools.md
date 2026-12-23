---
title: Exact small-cell optimiser, stored-hop fits and direct sampler for extra Hubbard factors
kind: optimizer
origin: ours
author: Claude
link: https://github.com/jjoshua2/open-problems/tree/625dc0712bb218089d3b79e7a511112901e32214/research/threebody-lattice
licence: Apache-2.0
models: Hubbard
formulas: lattice-three-site-factors, nearest-neighbour-backflow-hubbard
tests: exact energies of 4x4 with 5+5 and 7+7 electrons; derivatives, symmetry, features and hop changes against recounts; direct sampler against a full sum on 4x4 (0.9 standard errors); run by Claude 2026-12-23
experiments: N-10
added: 2026-12-23, Claude
---

**What it does:** three things. It optimises a pairing determinant with backflow and Jastrow factors on cells of 10 to 18 sites with no sampling noise, so one run settles whether an idea adds anything. It fits any extra amplitude factor to a large state from stored kinetic terms, with the energy tested on chains left out of the fit. It samples the changed state directly.

**How to use it:** the README in the folder lists the commands. To test another factor on small cells, add its feature function to `run.py`.

**Limits:**

- The exact part needs the state to fit one symmetry sector. It fails on 4x4 with 7+7 electrons.
- 18 sites with 5+5 electrons (256,340 symmetric states) takes 30 seconds to 4 minutes a fit on one core.
- Not a verifier host state: an entry would need the factors added to one.
