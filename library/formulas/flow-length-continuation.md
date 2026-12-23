---
title: Extend amplitude and kinetic prices to longer flows from two fitted lengths
origin: ours
source: bhatia-2005
models: HEG2D
status: derived
checked_how: square identity and geodesic re-derived; the nine locked interactions and joint savings reproduced to 2e-13 from the stored matrices, and the mean errors .228 and .521 recomputed, by Claude, 2026-12-23. Geodesic form confirmed in a review that cites Bhatia; the Bhatia-Holbrook paper itself was not opened
code: long-flow-state-arc
experiments: E-074, E-075, E-076, E-077
added: 2026-12-23, Claude
---

$$
\log\Psi\ni pP-\frac{L^2}{2\tau}D^T(x_0I+y_0H)^2(I+16H^2)^{-1}D,\qquad
(p,x_0,y_0,c)_m=(\cdot)_{16}+\frac{m-16}4\left[(\cdot)_{20}-(\cdot)_{16}\right]
$$

$$
G_m=G_{16}^{1/2}\left(G_{16}^{-1/2}G_{20}G_{16}^{-1/2}\right)^{(m-16)/4}G_{16}^{1/2}
$$

$$
I_{xy}\simeq-2x^TG_my,\qquad \Delta E_{x+y}\simeq(x+y)^TG_m(x+y)
$$

**Symbols:** $m$ flow steps of size $1/8$. $D$ and $H$ are the displacement and its derivative at the start, $P$ the softened potential term, $c$ six pair-Gaussian strengths. $G_m$ is the 10 by 10 matrix of kinetic products of the features after $m$ steps, in µHa per electron, averaged over the old state. $x$ and $y$ are the coefficient changes in the spectral part and the pair part.

**Why interpolate $x_0,y_0$ and not the stored coefficients:** the numerator stays a square, so the term keeps one sign at every length. The stored entries are $(p,\ y_0^2/16,\ x_0^2-y_0^2/16,\ 2x_0y_0)$. The eight-step law is $x_0=\frac12$, $y_0=4$.

The bounded amplitude is explained on [spectral-motion-amplitude](spectral-motion-amplitude.md).

**Density scaling used:** multiply $x$ by $\sqrt{50/r_s}$ and $y$ by $50/r_s$ when the matrices come from $r_s=50$.

**Fitted on:** the coefficients on one 26-electron sample at $r_s=50$; the matrices on an earlier one. The rule that each generalized eigenvalue shrinks by the same factor every four steps is a hypothesis.

**Tested on:** the same electrons at $r_s=42$, 16 to 32 steps, locked first (E-076). Errors of the two separate parts partly cancel in the joint value, and on the triangle the joint saving came out too low at every length (E-077). The first line for the interaction needs no assumption about a minimum; the other prices do.

**What it does not show:** that longer flows are worth it. They are not clearly better than 16 steps (E-074).

**In the code:** [arc_affine.py extrapolate](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/arc_affine.py#L4-L15), [arc_metric.py law](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/arc_metric.py#L18-L29), [arc_state.py wrap](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/arc_state.py#L6-L63).
