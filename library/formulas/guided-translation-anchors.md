---
title: Condition the gradient guide on the translation midpoint and shift
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex checked signed periodic quadrature, conditional variance, three negative controls, center-of-mass kinetic energy and two repetitions at both 128/31 twists by 2026-12-27.
code: cross-crystal-guide
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

Combine the [kinetic guide](kinetic-guide-distribution.md) with [bounded translation anchors](bounded-translation-anchors.md). A real pinned state $\psi$ has score $g=\nabla\log|\psi|$ in $r_s$ units. Sample $X$ from density proportional to $G=\psi^2 F$, with $F=1+|g|^2/c$ and $c=3N$ for $N$ electrons here. Given a common shift $h$, write $M$ for the midpoint configuration and $L,R=M\mp h/2$ for its endpoints. With probability $b=.65$ anchor $M=X$ and sample $h$ with wrapped Gaussian density $p$ relative to uniform measure. Otherwise choose one of $L,R$ uniformly as $X$ and draw a uniform shift.

For any density $f$, define $D_f=b p(h)f_M+(1-b)(f_L+f_R)/2$. At fixed $M,h$ the anchor probabilities are the three terms of $D_G$ divided by their sum. Consequently

$$
 W=\frac{\psi_L\psi_R}{D_G}
 =\mathbb E\left[\left.\frac{\psi_L\psi_R}{D_{\psi^2}F_X}\right|M,h\right],
 \qquad |W|\le\frac1{1-b},\qquad
 |W g_L\cdot g_R|\le\frac c{1-b}.
$$

The bounds follow from twice the absolute product being at most the sum of squares, applied first to amplitudes and then to endpoint gradient norms. Include the complete envelope gradient at all three anchors even when a common log amplitude cancels. Preserve the sign of the endpoint product.

Compute the signed ratio $\langle WB\rangle/\langle W\rangle$, where $B=(T_L+T_R)/2-Kg_L\cdot g_R$, $K=10^6/(2Nr_s^2)$, $T_j=-K\Delta\psi_j/\psi_j$ in µHa/e. Its population target is zero under the [periodic product identity](signed-kinetic-controls.md). Replacing the gradient product term by the potential with a plus sign gives the projected energy. Conditioning controls single-draw variance for fixed unnormalized products. It leaves signed normalization, endpoint kinetic poles and time correlations to check.

[Weights and score restoration](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/crystalguide.py#L62-L140) and [quadrature](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/crystalguide.py#L285-L337) on `codex/heg-cross-motion`. The [toy result](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/crystalGuideTest.json) matched energy 1.1240773286467487 within $10^{-14}$. Dropping the midpoint envelope score caused a pointwise density error above one.

A sector check uses $S_j=\sum_i g_{ji}$, the total score vector of endpoint $j$. The center-of-mass kinetic estimator is $(K/N)S_L\cdot S_R$ with the same signed ratio. It vanishes in expectation at zero total momentum. [cmcheck.py](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/cmcheck.py#L12-L52) also checks the signs of both primitive translations. On the [128/31 guide draws](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/cmcheck.json) projection gave −.0314 ± .0164 µHa/e compared with +3.751 ± .017 pinned. The negative estimate is compatible with zero at two chain errors. This check reuses the projected energy samples.

**Other problems**

Our inference for HEG3D requires a wrapped shift law and a validated signed primitive cell in three dimensions.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).
