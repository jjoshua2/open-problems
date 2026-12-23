---
title: Error of the energy when sampling something other than the trial, and heavy tails at the nodes
origin: paper
source: trail-2010
models: all
status: checked
checked_how: 2026-12-23 Claude. Eq. 13 of Trail and Maezono tested by Monte Carlo in 1D (0.00451 measured, 0.00444 predicted, times sample count). ESS forecast compared with arc_guide.py and exact on a grid. Tail exponents fitted on 4 million draws.
code: overlap-guide
experiments: E-167, E-168, E-161
carries_to: Hubbard, tJ
carry_tried: no
added: 2026-12-23, Claude
---

Sample from a density proportional to $\psi^2/w$, weight every point by w. For M independent samples the energy $\sum wE_L/\sum w$ has variance (Eq. 13)

$$
\sigma^2=\frac{1}{M}\left\langle\frac1w\right\rangle\left\langle w\,(E_L-E)^2\right\rangle .
$$

Averages are over normalized $\psi^2$. The smallest possible value is for $w\propto1/|E_L-E|$ (Eq. 20):

$$
\sigma^2_{min}=\frac1M\left\langle|E_L-E|\right\rangle^2 .
$$

**Forecast for a guide.** Let the trial have log amplitude A and the guide T, both relative to a state already sampled. The ESS you will get is

$$
\mathrm{ESS}(T)=\frac{\langle e^{2A}\rangle^2}{\langle e^{2T}\rangle\langle e^{4A-2T}\rangle},
$$

with averages over the old samples. Then subtract 2T from every log weight. For two states to be scored from one run, choose T to make the worse of the two ESS values as large as possible.

**Tails at the nodes.** Let x be the distance to a node, where $\psi^2\propto x^2$.

| Quantity | Grows like | Tail of its distribution | Variance |
|---|---|---|---|
| local energy | 1/x | $y^{-4}$ | finite |
| amplitude gradient times local energy (nodes fixed) | 1/x | $y^{-4}$ | finite |
| node-moving gradient times local energy | 1/x² | $y^{-5/2}$ | **infinite** |

With the last kind, a chain-scatter error bar can look settled and still be wrong, and more samples shrink the error only like $M^{-1/3}$. A guide that does not vanish at the nodes of the trial cures it.

**Symbols:** $E=\langle E_L\rangle$. w may have any constant factor.

**Holds when:** samples are independent. For chains multiply by the correlation time of $w(E_L-E)$.

**In the code:** forecast in [arc_guide.py lines 22 to 26](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/arc_guide.py#L22-L26), where samples may themselves come from a guide x. The physical weight removes the guide in [arc_path.py line 33](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/arc_path.py#L33). Our guides are positive factors on the same determinant, so they **keep** the zero at the nodes. They raise the ESS but do not cure the infinite variance of backflow or orbital gradients.

**Other problems** (our inference, not tested): the heavy tail at nodes also appears for lattice determinants, where configurations sit close to a zero.
