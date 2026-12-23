---
title: Why a backflow gain cannot be split into frozen nodal and amplitude corners, and the path-derivative replacement
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: discontinuity/divergence derived and 1D smoothing integral computed (kinetic ~0.39/eps); path-derivative binning tested on N=3 polarized trap toy, direct MCMC, by Muse, 2026-12-23 (O-15)
code:
experiments: O-15
carries_to: Hubbard, tJ
carry_tried: no
added: 2026-12-23, Muse
---

$$
\Psi_{\rm node}=\operatorname{sign}D(Y)\,|D(X)|J,\qquad
\Psi_{\rm amp}=\operatorname{sign}D(X)\,|D(Y)|J,\qquad
\frac{dE}{dt}=2\,\mathrm{Cov}(E_L,O_t),\ O_t=\delta\cdot\nabla_Y\log D(Y)
$$

**Symbols:** $D$ determinant, $Y=X+t\delta(X)$ backflow map, $J$ Jastrow, $E_L$ local energy. First two are the naive frozen corners; third is along $\Psi_t=D(X+t\delta)J$.

**Holds when:** The frozen corners are discontinuous across the moved/old nodal surface wherever the retained amplitude is nonzero there, so they are not in $H^1$ and their kinetic energy is infinite; smoothing the sign over width $\varepsilon$ gives kinetic $\sim C/\varepsilon$. Any finite nodal percentage therefore depends on the regularisation. The path derivative is well defined and its covariance contribution can be binned by node-distance proxy $|D(Y)|/|\nabla D(Y)|$; report absolute binned contributions with the cutoff stated, not fractions when $dE/dt$ is near zero. Toy test: nearest-decile share of $dE/dt$ was 0.37-0.42 (a=+0.18, N=3 trap); shares blew up when $dE/dt$ crossed zero (a=-0.15). Related: [moved-node-backflow-and-pairing](moved-node-backflow-and-pairing.md), [motion-amplitude-interaction-law](motion-amplitude-interaction-law.md).

**In the code:** research/o15-node-amplitude/ on branch o15-node-amplitude-muse at 8c179c76b8c95242ba4d1c5d075903ee040a99d8 (o15.py, results.json).

**Other problems** (our inference, not tested): same obstruction for lattice backflow sign/amplitude splits; use path-derivative binning or fixed-node comparisons there too.
