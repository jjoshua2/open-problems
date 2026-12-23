---
title: Stretched hydrogen chain as free-atom 1s determinants
origin: ours
source: pfau-2020
models: Hchain
status: derived
checked_how: Muse 2026-12-23: own NumPy direct sampling, antisymmetry included, N=1 local energy exactly -0.5; 8 cells 4-10 atoms at 10/15 bohr below listed values (Q-17 log)
code: mean-field-determinant-builders
experiments: Q-17
carries_to: HEG3D
carry_tried: no
added: 2026-12-23, Muse
---

$$
\Psi=\det{}_{\uparrow}\!\left[e^{-|\mathbf r_i-\mathbf R_a|}\right]\,
\det{}_{\downarrow}\!\left[e^{-|\mathbf r_i-\mathbf R_a|}\right]\,
\exp\!\Big(\sum_{i<j} a\,e^{-r_{ij}/L}\Big),\qquad a=0\ \text{or}\ -0.8,\ L=1.5
$$

**Symbols:** hartree per atom, nuclear repulsion included. Atoms on a line
at spacing $R=10$ or $15$ bohr; up-spin orbitals sit on even sites,
down-spin on odd sites (alternating pattern). $a,L$ are the optional pair
(Jastrow-like) factor: $a<0$ suppresses close electron pairs, contact slope
of $\log\Psi$ from the pair term is $-a/L=0.53$ at the fitted point.

**Holds when:** $R\gg1$ bohr, so atoms are nearly free ($E\to-0.5$/atom)
and exchange between same-spin sites is exponentially small; measured
energies sit $0$--$2\times10^{-5}$ Ha/atom below the listed neural-network
values at 4--10 atoms. It is a simple limit, not a discovery. Changing the
orbital exponent $\zeta\ne1$ was rejected: local-energy std grew $\sim4\times$.

**In the code:** branch `q17-hchain-stretched-muse` at `f03901d3736f`,
`q17-hchain/hchain.py` (own implementation, NumPy only).

**Other problems** (our inference, not tested): the same free-atom
determinant start could seed dilute 3D electron-gas crystal states, where
localized orbitals replace plane waves.
