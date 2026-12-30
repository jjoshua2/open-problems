---
title: Relative normalization from reciprocal cross probabilities under two gradient guides
origin: standard
source:
models: HEG2D
status: derived
checked_how: Tested with unequal guides and three independent scale choices on a periodic toy, then a same-state HEG control
code: angle-bridge-square
carries_to: HEG3D, Hchain
carry_tried: no
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

For $i=a,b$, draw independent chains with unnormalized laws $h_i=i^2(1+\gamma_i|\nabla\log|i||^2/C)$. In the square example $C=3N$ and $\gamma_i$ is zero or one. Fix a log offset on a disjoint pilot and put $D=h_a+h_b$.

$$
z=\frac{\langle h_b/D\rangle_{h_a}}{\langle h_a/D\rangle_{h_b}}
=\frac{\int h_b}{\int h_a},\qquad
I(F)=\langle F/D\rangle_{h_a}+z\langle F/D\rangle_{h_b}
=\frac{\int F}{\int h_a}.
$$

Both cross terms integrate the same nonzero product $h_a h_b/D$ before normalization. Apply $I$ to *physical* numerators and denominators. Recompute $z$ after each chain deletion, holding the other law fixed. Add the two jackknife variances. For blocked estimates differentiate the entire map including $z$. Small cross probabilities can make this unusable even though ordinary weights are bounded.

[Code](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/bridge21.py#L30-L99), [identical-state test](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/data/brcontrol.json), [signed control](paired-energy-differences.md). Transfer to other continuum systems with a positive guide is our inference.
