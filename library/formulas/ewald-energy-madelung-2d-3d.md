---
title: Ewald energy of the electron gas with background and Madelung term, 2D and 3D
origin: standard
source: 
models: HEG2D, HEG3D
status: checked
checked_how: Claude 2026-12-23: verifier code run on 5 one-electron lattices and 4 multi-electron crystal cells against known Wigner crystal constants (6 digits), and two random configurations at three splittings (agree to 1e-15)
code: verifier-electron-gas-scorer
experiments: 
added: 2026-12-23, Claude
---

$$
E_C=\sum_{i<j}\phi(\mathbf r_i-\mathbf r_j)+\tfrac12 N\xi ,\qquad
\phi(\mathbf r)=\sum_{\mathbf R}\frac{\mathrm{erfc}(\kappa|\mathbf r+\mathbf R|)}{|\mathbf r+\mathbf R|}+\sum_{\mathbf G\neq0}c(G)\cos(\mathbf G\cdot\mathbf r)-b
$$

$$
\xi=\sum_{\mathbf R\neq0}\frac{\mathrm{erfc}(\kappa R)}{R}+\sum_{\mathbf G\neq0}c(G)-\frac{2\kappa}{\sqrt\pi}-b
$$

$$
\text{3D: } c=\frac{4\pi}{\Omega}\frac{e^{-G^2/4\kappa^2}}{G^2},\  b=\frac{\pi}{\kappa^2\Omega}\qquad
\text{2D: } c=\frac{2\pi}{\Omega}\frac{\mathrm{erfc}(G/2\kappa)}{G},\  b=\frac{2\sqrt\pi}{\kappa\Omega}
$$

**Symbols:** energies in hartree, lengths in bohr. $\mathbf R$ are cell vectors, $\mathbf G$ reciprocal vectors, $\kappa$ the splitting (the result does not depend on it), $\Omega$ the cell volume (3D) or area (2D): $N 4\pi r_s^3/3$ or $N\pi r_s^2$. $\xi$ is the energy of an electron with its own images and background, so it is negative. The sum is over pairs $i<j$. Written over $i\neq j$ it needs a factor 1/2.

**Reference values** (one electron per cell, energy per electron $\xi/2$ in hartree at $r_s=1$, scales as $1/r_s$). Multiply by 2 for rydberg.

| lattice | $\xi/2$ |
|---|---|
| simple cubic | -0.8800594 |
| bcc | -0.8959293 |
| fcc | -0.8958736 |
| square | -1.1002444 |
| triangular | -1.1061026 |

In units of the box side, $\xi L=-2.8372975$ (cube) and $-3.9002649$ (square).

**Holds when:** neutral periodic cell with a uniform background, charges on a plane with the 3D interaction $1/r$ in 2D. No finite-size correction is included.

**In the code:** [constants](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/continuum.py#L128-L192) and [energy](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/continuum.py#L194-L221). The verifier picks $\kappa=6/(1.5 d_{min})$ with $d_{min}$ the smallest spacing of lattice planes, and requires its $\xi$ to match a second splitting to 1e-10.
