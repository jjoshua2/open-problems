---
title: Four-step pair flow in front of the pairing state (PR 42)
origin: ours
source:
models: HEG2D
status: mismatch
checked_how: Claude, 2026-12-23: the formula rebuilt with explicit loops agrees with the packaged state to 1e-13. The PR and README call the velocity a Fourier expansion with Fourier modes and call every term infinitely smooth. The code (state_ode_smagp.py lines 64 to 65 and 112 to 128) sums six periodic Gaussians in real space, and the base pair term and features have only two continuous derivatives. Energies are not affected
code: pairing-and-flow-state-2d
experiments: E-096, F-061, F-062
added: 2026-12-23, Claude
---

$$
X\leftarrow X+\tfrac14F(X)\ \ \text{(four times)},\qquad
F_i=-\frac{\pi}{156}\sum_{j\ne i}\sum_{b=1}^{6}s_b^{\sigma_i\sigma_j}\sum_{\mathbf m}(X_{ij}+\mathbf m)\,e^{-\lambda\beta_b|X_{ij}+\mathbf m|^2},\qquad \beta=(0.65,1,1.6,2.5,4,6.5)
$$

$$
\log|\Psi|(Y)=\log|\Psi_0|(X_4)+R(Y)-R(X_4),\qquad R=\sum_{i<j}\gamma_{ij}\,r\,e^{-(4r/r_s)^2},\quad r=\frac L\pi\sqrt{\textstyle\sum_a\sin^2(\pi d_a/L)}
$$

**Symbols:** $X=Y/L$ fractional coordinates, $\lambda=4\pi^2N/26$, so the six Gaussian widths are 1.78, 1.44, 1.14, 0.91, 0.72 and 0.56 $r_s$ at any $N$. $\mathbf m$ runs over the images $-1,0,1$ on each axis. $s_b$ are 12 fitted numbers, 6 for like and 6 for unlike spins. $\gamma=1/3$ or $1$.

**What the two texts get wrong:** there are no plane waves in the velocity, only pair Gaussians, the same six widths as in [our fixed layer](packaged-motion-amplitude-layers.md). A reader who rebuilds it from the PR text gets another state.

**Direction:** here the determinants and the whole base state are evaluated at the *forward* flowed point. The fixed layers of [#26](https://github.com/quantum-many-body-leaderboard/open-problems/pull/26), [#53](https://github.com/quantum-many-body-leaderboard/open-problems/pull/53), [#55](https://github.com/quantum-many-body-leaderboard/open-problems/pull/55) invert the flow instead. The two agree only for small steps.

**No volume factor and no motion cost:** the two amplitude numbers in the checkpoint are zero and unused. The state is a valid trial function either way.

**Contact:** the $R$ terms restore the unlike-spin slope. We measured 1.00001 on the packaged state.

**In the code:** [state_ode_smagp.py](https://github.com/jjoshua2/open-problems/blob/851419b14217eaee5c73ff9491fcd2403f9fc664/qmbl-heg2d-ode-combined/state_ode_smagp.py#L112-L175).
