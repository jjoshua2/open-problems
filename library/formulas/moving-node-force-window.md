---
title: A finite training metric and force window near a moving node
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-26 to 2026-12-27. Compared signed derivatives at two step sizes and two score bands in 128/31 Cross batches. Repeated the solve at twice the cutoff, checked whitening and compared frozen updates by two signed bridges.
code: pinned-motion-probes
experiments:
experiment_log: X-heg-cross-motion
carries_to: HEG3D
carry_tried: no
added: 2026-12-27, Codex
---

For a real pinned trial, use scaled Cartesian coordinates $X$ and signed tangents $O_i=(\partial_i\psi)/\psi$ of parameters $\theta_i$. Write $q=|\nabla_X\log|\psi||^2$, $y=\min(1,cN/q)$ with $y=1$ at $q=0$. Use $c=6$ here. On spatial columns set $D_i=y\nabla_X O_i$ and $f_i=9y-15y^2+7y^3$. On smooth amplitude columns set $D_i=\nabla_X O_i$ and $f_i=1$. For $N$ electrons, density radius $r_s$ in bohr and local energy $E_L$ in µHa/e, use

$$
b_i=\langle f_i(E_L-\bar E_L)(O_i-\bar O_i)\rangle,\qquad
G_{ij}=\frac{5\times10^5}{Nr_s^2}\langle D_i\cdot D_j\rangle .
$$

Bars are ordinary pinned means within a job. Near a simple zero at normal distance $s$, $q$ scales as $s^{-2}$ and $\nabla O_i$ can diverge as $s^{-2}$. Multiplying by $y$ keeps that column finite. In the flat approximation $y=x^2$ for $x=|s|\sqrt{cN}<1$. The integral $\int_0^1(9x^2-15x^4+7x^6)\,dx=1$ preserves the leading constant normal contribution to the force under squared-amplitude sampling. The window peaks at $81/49$ and amplifies part of the sample. Curved or multiple zeros and nonlocal scores can bias it.

For each whitened scalar or compensated spatial block $Q$ of width $k$, take $h=Q^Tb$, $U=Q^T\operatorname{Cov}(b)Q$, $v=\operatorname{tr}(U)/k$ and $\tau^2=\max(h^Th/k-v,v/4,10^{-16})$. The block contributes
$-Q[(\tau^2+v/2)I+U/2]^{-1}\tau^2h$
before step limits. This empirical shrinkage uses chain deletions with recomputed means. It conditions on the measured metric and chosen coordinates.

[Force and metric](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/flex.py#L92-L254) · [Schur whitening and shrinkage](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/flex.py#L258-L347) · [Related noise bias](noisy-kinetic-metric-step.md). The proxy $2b^Td+d^TGd$ for parameter change $d$ does not include the full curvature.

Doubling the cutoff preserved the compensated spatial direction approximately, with metric cosines .993 in the [fluid](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/mxGflexFlex.json) and .987 in the [crystal](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/mxCflexFlex.json). The metric lengths shrank from .271 to .163 and .410 to .296 respectively. The original pinned training proxy predicted savings of .223 and .353 µHa/e. Independent [signed gain measurements](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/flex_result.json) gave .224 ± .009 and .324 ± .021 for the full steps. The measured crystal includes translation projection. These are two selected steps at one cell, with bridge balance and split warnings. They cannot calibrate the window or establish the best threshold.

Our inference for HEG3D is to validate the score threshold and gradient spectrum on fresh cells.

[Research log](../../log/2026-12-27-X-heg-cross-motion-Codex.md)
