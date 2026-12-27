---
title: A smooth Bragg phase anchor for a translation-invariant signed crystal
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-26. Tested branches, weak modes, wraps, odd swaps, common shifts, total gradient and kinetic step halving on the 91/40 C trial. The inherited cusp has a residual.
code: bragg-origin-crystal
experiments:
experiment_log: X-heg91-gamma
carries_to: HEG3D
carry_tried: no
added: 2026-12-27, Codex
---

For $N$ particles at scaled positions $x_a$ in units of $r_s$ bohr, take primitive rows $C$ at 60° and reciprocal rows $b_1,b_2$ of $2\pi C^{-T}$. Write $b_3=b_1+b_2$. With $i=1,2$,

$$
\rho_j=N^{-1}\sum_a e^{\mathrm i b_j\cdot x_a},\qquad
z_i=\rho_i+1.5\,\rho_3\overline{\rho_{3-i}},\qquad
\theta=(\arg z_1,\arg z_2)C/(2\pi).
$$

Both terms of $z_i$ pick up the same phase under a translation $t$, so $\theta$ moves by $t$ modulo primitive shifts. Write $Dt$ for the vector that shifts all $N$ particles by $t$. For a signed pinned state $f$ periodic under those shifts define

$$
\Phi(x)=G(x)\sum_j w_j f(x-D\theta+D a_j),\qquad
G=\exp\left[-\sum_i(0.012^2/d_i)^4\right],\quad d_i=|z_i|^2-0.001^2.
$$

Set $\Phi=0$ when either $d_i\le0$, before using a singular phase. The gate extends smoothly by zero. It adds zeros and can penalize states with weak order. On the polarized 91-site Gamma lattice the column permutations on crossing phase branches have odd cycle lengths. Hence $\Phi$ is invariant under arbitrary common translations, preserves one-particle wraps and is antisymmetric. Full rotational symmetry need not follow. The coefficients and cutoffs are heuristics tested only on this cell.

The one-point rule uses $a_0=0,w_0=1$. The seven-point rule adds a regular hexagon of radius $2\sigma$ aligned with $C$, with weights proportional to $1/2$ at the center and $e^2/12$ each outside. A circular Gaussian with coordinate variance $\sigma^2$ has radial moments $2\sigma^2,8\sigma^4$ of orders two and four. Weights $1/2,1/12$ reproduce these and the hexagon averages angular harmonics through order five. The factor $e^2$ removes the Gaussian density at that radius for approximate flat integration. Exact translation invariance holds at either order. Equality to the [Haar projection](translation-projected-energy.md) generally does not.

**Derivative check.** For each shifted argument $y=x-D\theta+D a_j$ write $J=\partial\theta/\partial x$, and $H$ for the Hessian of the signed amplitude $f$ at $y$. With $\langle\cdot,\cdot\rangle_F$ the elementwise inner product,

$$
\Delta_x f(y)=\Delta_y f-2\langle J,(HD)^T\rangle_F+
\langle JJ^T,D^THD\rangle_F-(\Delta_x\theta)\cdot D^T\nabla_y f.
$$

This follows by contracting the Hessian with $(I-DJ)(I-DJ)^T$ and adding the curvature of the coordinate map. The [native implementation](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/transl91.py#L72-L170) differences signed gradients along the two common translations, combines the endpoints and then adds the log gate. [Checks at $\sigma=0.068$](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/data/translg91testCr01p96a4s60000201w0.068H.json#L1588-L1665) found total log gradients below $1.5\times10^{-14}$ and kinetic changes below $3.3\times10^{-7}$ µHa/e on halving the difference step. Both rules retained a [like-spin cusp defect](pair-cusp-with-backflow.md) of about $-0.0133$ in one scaled pair scan. See the [signed sum](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/transl91.py#L18-L69) and [replay](../code/bragg-origin-crystal.md).

**Other problems** (our inference). A 3D crystal needs three independent covariant phases, a new signed cell check and a separate quadrature rule.

[Experiment X-heg91-gamma](../../log/2026-12-27-X-heg91-gamma-Codex.md).
