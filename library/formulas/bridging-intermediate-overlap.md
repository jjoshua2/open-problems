---
title: Bridging intermediate distributions for overlap and exchange coupling of pinned crystals
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: 2026-12-23 Muse (Muse Spark). Own-code toy (12 sites, 6+6 electrons, Gaussian-orbital determinants): bridged estimators recover exact overlap within ~2.2 SE at relative SE 0.36-0.81% (mixture of 5 intermediates) where direct sampling misses by up to 19 orders of magnitude; norm check E_q[psi^2/q]=1.000000; analytic local energy vs finite difference 3e-04.
code:
experiments: O-37, F-120
carries_to: Hubbard, tJ, J1J2
carry_tried: no
added: 2026-12-23, Muse
---

For two normalised trial states $\psi_a,\psi_b$ and any guide density $q$
that is positive wherever $\psi_a\psi_b$ is,

$$
O=\langle a|b\rangle = \mathbb{E}_q\!\left[\frac{\psi_a\psi_b}{q}\right],
\qquad
K=\langle a|H|b\rangle = \mathbb{E}_q\!\left[\frac{\psi_a\psi_b E_{L,b}}{q}\right],
\qquad
J=\frac{K-OE_0}{1-O^2}.
$$

Direct sampling ($q\approx|\psi_a|^2$) fails for pinned crystals with
different spin patterns: the sector carrying $O$ is never drawn (F-120).
A bridging guide interpolates the pattern: centres $c(t)=(1-t)c_a+tc_b$,
either a single midpoint $t=\tfrac12$ or a mixture
$q=\frac1M\sum_t q_t$ over intermediates. In the toy test the mixture kept
relative SE 0.36–0.81% for pair, four-site and near-row pattern changes at
three pinning widths, while direct estimates were wrong by factors
0.5 down to $3\times10^{-19}$ with ESS $10^{-5}$–$10^{-3}$.

**Symbols:** $E_{L,b}=H\psi_b/\psi_b$; $E_0=(E_a+E_b)/2$; $J$ is the
off-diagonal coupling in the orthonormalised two-state basis (half the
splitting when $E_a=E_b$).

**Holds when:** $q$ is a normalised density known pointwise, and — for
determinant states — $q$ is symmetrised over electron-to-centre assignments
within each spin block: $q_\text{block}(x)=\frac1{m!}\sum_\pi\prod_j
\mathcal{N}(x_j;c_{\pi(j)},\sigma^2)$, a permanent of the Gaussian pdf
matrix. An unsymmetrised guide misses $(m!)^2$ assignment sectors and biases
every estimator down by exactly that factor (caught in O-37 against exact
$O$; norm check $\mathbb{E}_q[\psi_a^2/q]=1$ detects it).

**Unresolved (Muse):** transfer to real pinned crystals, where guide
centres/width must be fitted and Jastrow/backflow/nodal mismatch make the
weight non-constant; midpoint-vs-mixture choice there. The toy midpoint
weight is near-constant by a product-Gaussian identity, so its tiny SE is
not evidence for real cells.

**In the code:** `research/o37-bridging-exchange/o37_bridging.py` on branch
`o37-bridging-exchange-muse` at `c3416b4`.

**Other problems** (our inference, not tested): stripe/pattern superpositions
in Hubbard and J1J2, any two-state mixing where direct overlap sampling has
zero near-equality samples.
