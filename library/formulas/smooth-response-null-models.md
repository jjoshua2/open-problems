---
title: Null models for a suspected transition: cube rule, covariance transfer and cumulants
origin: ours
source: krotscheck-2020
models: HEG2D
status: derived
checked_how: Eq. 2.13 of arXiv 1912.05685 read online: same form as ours with U = 2V/t, but it is for the density channel of neutron matter; cumulant recursion exact on a 1D toy to fourth order tested numerically by Claude, 2026-12-23
code: spin-response-tools
experiments: V-008, V-005, V-006, E-011, V-003, E-004, V-009, F-011, F-023
added: 2026-12-23, Claude
---

$$
S^{-2}=S_0^{-2}+U\ \Rightarrow\ \delta S=\left(\frac S{S_0}\right)^3\delta S_0-\frac{S^3}2\,\delta U
$$

$$
\delta\langle Y\rangle\simeq C_{YX}\,C_{XX}^{-1}\,\delta\langle X\rangle
$$

$$
\frac{d^n\langle A\rangle_u}{du^n}=a_n,\qquad a_n=\mathrm{cov}(A,D^n)-\sum_{j=1}^{n-1}\binom nj\mu_ja_{n-j}\qquad(p_u\propto p_0e^{uD})
$$

**Symbols:** $S_0$ free and $S$ interacting structure factor, $U$ the interaction term ($2\tilde V/t(q)$ in the paper, $t=\hbar^2q^2/2m$). $X$ are low wavevector powers, $Y$ any other observable, $C$ covariances within one state. $D$ is the centered log ratio of the two endpoint densities, $\mu_j=\langle D^j\rangle$, all taken at the point $u$ where the derivative is wanted.

**What each one is for**

1. **Cube rule.** Predicts how much a small change of the occupied momenta is amplified. It drops $\delta U$ and is our own extension to the spin channel. It worked for the twist dependence below $qr_s=3$ and fails where the free contrast is exactly zero (V-008).
2. **Covariance transfer.** Exact to first order for a change of log amplitude. Predicts high-$q$ changes from low-$q$ ones without a fit to the target. Center the covariance inside each twist first, or the answer leaks into the prediction. Applying it to a change of twist, which also changes the determinant, is a hypothesis. It passed a forecast on a new 128-electron cell (E-011).
3. **Cumulants.** Even a straight line in log density bends every observable. Subtract this curvature before calling a bump between two densities a peak (V-003, E-004).

**Holds when:** used as a control. If the signal is explained, there is no evidence for a new phase. If it is not, that still does not prove one.

**In the code:** [spectra/law.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spectra/law.py), [spinfit/suscept.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spinfit/suscept.py#L5-L30), [competition/tilt.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/competition/tilt.py#L5-L37), [winding/skew.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/winding/skew.py#L5-L18).
