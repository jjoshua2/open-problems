---
title: Structure factors, spin quadrupole and their free and linear-response controls
kind: analysis
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spectra/spin.py
licence: Apache-2.0
models: HEG2D
formulas: structure-factors-and-size-scaling, smooth-response-null-models, bond-order-without-shared-electrons
tests: quadrupole kernel, free value and free covariance reproduced independently (Claude 2026-12-23); Fock-space check of 81 entries in lowq/data/exchange.json; exterior.py compares with direct determinants (verify=True)
experiments: V-005, V-008, V-010, E-011, V-003, F-011, F-012, E-020, E-023, E-013, F-023
added: 2026-12-23, Claude
---

**What it does:** spin powers for all modes of a triangular cell ([spectra/spin.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spectra/spin.py)), free covariances ([lowq/exchange_cov.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/exchange_cov.py)), prediction of high modes from low ones ([spinfit/suscept.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spinfit/suscept.py)), pooling four densities with common normalization ([lowq/pool.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/pool.py)), a scan for a peak that corrects for searching many modes ([lowq/search.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/search.py)), disjoint bond sums ([lowq/order.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/order.py)).

For local patterns, `probabilities(x)` in [shells/exterior.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/shells/exterior.py) takes each electron and its six nearest neighbors with two or four like spins. It returns the exact free probability of each placement of the minority pair, with positions and other spins fixed. Twisted triangular version: [lattice/texture.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lattice/texture.py). Subtract it from the observed frequency of straight pairs.

**How to use it:** use these before reading a bump in $S_s(q)$ or a nonzero quadrupole as a phase.

**Limits:** cell shapes (64, 120, 128 electrons) and twists are written into the scripts. The local probabilities are exact only for free electrons times spin-independent factors, so a spin-dependent Jastrow or backflow can break them without any new phase.
