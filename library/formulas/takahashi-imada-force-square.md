---
title: Takahashi-Imada squared-force correction to a short imaginary-time step
origin: paper
source: chin-2004
models: HEG2D
status: checked
checked_how: 2026-12-23 Claude. Compared Chin Eqs. 5.3 and 5.6 with core_laws.py. Commutator checked on a grid to 1e-12. Trace error falls with order 3.9 to 4.0 with the correction and 1.9 to 2.0 without, for a harmonic and a quartic well.
code:
experiments: F-049, E-100
added: 2026-12-23, Claude
---

For $H=-\tfrac12\nabla^2+V$ the potential factors at both ends of a step of imaginary time s become

$$
\exp\left[-\frac s2V-\frac{s^3}{48}\sum_i|\nabla_iV|^2\right].
$$

Over the whole step the correction adds up to $-\frac{s^3}{24}\sum_i|\nabla_iV|^2$, because

$$
[V,[T,V]]=\sum_i|\nabla_iV|^2,\qquad T=-\tfrac12\nabla^2 .
$$

**Symbols:** hartree and bohr, s in inverse hartree, V the **total** potential energy, $\nabla_i$ the gradient for electron i. With mass m the commutator is $\hbar^2/m$ times the sum.

**Holds when:** you take a trace. Then the error of the free energy falls like $s^4$ instead of $s^2$. The propagator itself, and a trial state made from it, gain no order.

**In the code:** [core_laws.py lines 13 to 22](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-laws/core_laws.py#L13-L22) adds $-\tau^3|\nabla V|^2/24$ to $-\tau V$, using the softened potential, then multiplies the sum by $t$. The factor in the code reads $-\tau/(24L^2)$ because it squares $\tau L\nabla V$.

**Note on longer paths:** the code scales the whole rate with t. For a path of effective time $s=t\tau$ the formula would need $t^3\tau^3$. The published test in F-049 has $t=1$, where the two agree. For the eight-step arm ($t=1.6$) the stored force term is 2.56 times too small. The [note](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-laws/README.md#L62) states the form it used, $-t\tau^3$, so this is a choice and not a slip. It changes no conclusion: the effect at $t=1$ was .001 ± .001 µHa/e.
