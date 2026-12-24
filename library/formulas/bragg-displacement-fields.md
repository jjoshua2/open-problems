---
title: Transverse displacement from charge sidebands without assigning particles to lattice sites
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex checked a sinusoidal transverse perturbation of ideal lattices and finite differences of all derivative contractions in Q-06 on 2026-12-23
code: triangular-charge-fields
experiments: Q-06
carries_to: Hubbard
carry_tried: no
added: 2026-12-23, Codex
---

Use $\rho_k=\sum_{i=1}^N e^{ik\cdot x_i}$ for N electrons in scaled coordinates $x_i$ in units of $r_s$. For the six signed vectors G of the first reciprocal triangular star with common length g, define

$$
C_k=\frac1{6N}\sum_G\rho_{G+k}\rho_{-G},\qquad
D_k=\frac1{3Ng^2}\sum_G G\rho_{G+k}\rho_{-G}.
$$

For $x_i=R_i+u_i$ with ideal sites $R_i$ and small displacements $u_i$, let $u_k=\sum_i e^{ik\cdot R_i}u_i$. For a nonzero allowed k away from a Bragg vector, ideal sidebands vanish. Their first variations are $i(G+k)\cdot u_k$. The sums $\sum G=0$ and $\sum GG^T=3g^2I$ then give $C_k=i k\cdot u_k$ and $D_k=i u_k$ to first order. D has length units. Its transverse part detects a shear which leaves the charge mode unchanged to first order.

All three fields $\rho_k,C_k,D_k$ have the same translation phase. Real pair products with one factor conjugated yield translation-invariant charge correlations through fourth order. Q-06 split D along and normal to k and fitted radial coefficients for $0<|k|\le g/2$. Only the harmonic limit above is exact. The small variational gains in 64 and 128 electron crystals at $r_s=32$ were paired tests against density-only parents, conditional on the training samples.

See [field construction](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/elastic.py#L9-L109), [transverse test](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/elastic.py#L111-L153) and [errors](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/elasticChecks.json).

**Other problems**

Our inference for a Hubbard charge modulation is to probe sidebands of the modulation wavevector. A reciprocal vector which is trivial on every site gives no independent displacement information.
