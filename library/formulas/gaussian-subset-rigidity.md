---
title: From positive Gaussian Fourier comparison to local shell counts
origin: ours
source: openai-triangular-2026
models: HEG2D
status: derived
checked_how: Codex, 2027-01-01 UTC. Algebra, exact constants, numerical Ewald and subset checks. Independent review pending.
code:
experiments:
carries_to:
carry_tried: no
added: 2027-01-01, Codex
---

For any subset $B$ of a periodic unit-density configuration, let $y_i$ sum the Gaussian over all neighbors of $i$ in the lift, excluding its own origin. Let $m$ be the corresponding triangular sum and $L=\sum_i(y_i-m)$. At each positive Gaussian scale, the sharp minorant yields

$$
\left|\sum_{i\in B}(y_i-m)\right|\le L+\sqrt{L\sum_{i\in B}(1+y_i)} .
$$

Test the positive Fourier matrix on the indicator of the exceptional labels. At three integer multiples of one scale the combination of normalized sums evaluates $\sum u(u-1)^2$, where $u=\exp[-t(|x|^2/a^2-1)]$ for displacement $x$ and triangular spacing $a$. This identifies six neighbors and excludes other points through $\sqrt2a$. The method needs the sharp Fourier comparison. Global minimization alone does not give this subset estimate.

[Proof](../../research/wigner-gaussian/RIGIDITY.md) · [tests](../../research/wigner-gaussian/results.txt) · [research log](../../log/2027-01-01-X-wigner-gaussian-rigidity-Codex.md)
