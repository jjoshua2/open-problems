---
title: Directional density triplets with matched mean squared wave number
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-26 to 2026-12-27. The self-test passed on both cells with 14 and 50 tilted triangles. Checked distinct-label sums, free exchange, permutations, wraps, translations and ideal lattices. Pooled all six Cross batches at 128/31.
code: triangular-triplet-pool
experiments:
experiment_log: X-heg-cross-motion
carries_to: HEG3D
carry_tried: no
added: 2026-12-27, Codex
---

For a closed nonzero triangle $q_1+q_2+q_3=0$ use $u_a=N^{-1}\sum_j e^{i q_a\cdot x_j}$, $Z=\prod_a u_a$ and $P=\sum_a |u_a|^2/3$ for $N$ spin-polarized electrons. Lengths are in units of $r_s$ and wavevectors in $1/r_s$. The normalized [distinct density product](density-triangles.md) is
$$
T=\frac{N^2\operatorname{Re}Z-3NP+2}{(N-1)(N-2)}.
$$
Global shifts leave $Z$ unchanged. Phase closure $\langle\operatorname{Re}Z\rangle/\langle|Z|\rangle$ retains repeated labels. Report it separately.

Compare the primitive Bragg triangle of radius $g$ with closed triangles whose legs are between $.9g$ and $1.1g$ and within 10° of an axis turned 30° from the Bragg directions. Retain one representative per permutation and overall inversion. Group by $s=\sum_a|q_a|^2/(3g^2)$ below one and at or above one, with group means $l,h$. Use equal weights inside each group and upper-group mass $(1-l)/(h-l)$. The resulting $\langle s\rangle=1$ cancels the linear radial term of an isotropic, differentiable, permutation-symmetric signal expanded around equal leg lengths. Curvature and torus anisotropy remain. Subtract the weighted tilted mean of $T$ from the star value on the same frames.

For a polarized free closed shell $F$, write $a,b,c$ for the three integer shifts and $n_k$ for membership in $F$. The distinct free expectation is
$$
T_0=\frac{\sum_{k\in F}n_{k-c}(n_{k+a}+n_{k+b})}{N(N-1)(N-2)}.
$$
Only the two positive three-cycles in the Slater density survive. Every other permutation leaves an isolated nonzero Fourier leg. This reference controls free exchange at the actual twist. It cannot remove all interacting shell effects.

[Geometry and observables](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/star.py#L18-L128) · [Exact controls](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/star.py#L244-L292).

The [128/31 Cross results](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/starpool128r31X0X1X2X3X4X5.json) give fluid star minus tilted $T$ of $(22.68\pm1.95)\times10^{-6}$ at twist 10 and $(55.48\pm1.84)\times10^{-6}$ at 11. Free $T$ vanishes on both triangle families at both twists, even though free power has a directional contrast. The equal-twist closure contrast was .03923 ± .00138 in the fluid and .76896 ± .00023 in the crystal. Errors are chain SEs. Start splits flagged several jobs including the primary crystal contrast at X5 twist 11. This small, twist-sensitive fluid signal survives the free exchange control. Neither the control nor the radial match removes interacting shell effects or preferred axes in the trial. This single cell cannot establish long-range order.

Our inference for HEG3D is to choose a closed triplet of the relevant reciprocal star and match its radial controls under a cubic group. The present angular selection is two-dimensional.

[Research log](../../log/2026-12-27-X-heg-cross-motion-Codex.md)
