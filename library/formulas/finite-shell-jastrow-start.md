---
title: Starting charge shells: RPA minus what the state already has
origin: ours
source: kwon-1993, holzmann-2003
models: HEG2D
status: derived
checked_how: target shells recomputed from scratch (exact match), pair-sum normalization tested numerically, and all four errors .06876, .02065, .00521, .00516 reproduced, by Claude, 2026-12-23. Eq. 8.19 of the QMCPACK manual that the note cites could not be reached
code: finite-shell-start
experiments: V-065, V-066, E-082, F-090
added: 2026-12-23, Claude
---

$$
p_K=T_K-U_K-Nc\,D_K^2+\delta,\qquad \delta=\frac1{2N}\ \ \text{or}\ \ \delta=-(T-U-NcD^2)_{\text{first shell left out}}
$$

$$
U_K=2\pi\int_0^{1/2}xu(x)J_0(Kx)dx,\qquad D_K=2\pi\int_0^{1/2}x^2\eta(x)J_1(Kx)dx
$$

**Symbols:** box side 1, $K=2\pi|m|$. $T_K$ is the [RPA coefficient](rpa-charge-jastrow-2d.md) with the finite-cell $S_0$. $p_K$ multiplies $|\rho_K|^2-N$ once per $\pm K$ pair. $u$ and $\eta$ are the spin averages of the pair function and the displacement function. The state also holds $\frac c2\sum_i|\sum_j\eta_{ij}\mathbf x_{ij}|^2$, whose quadratic part in a uniform gas is $NcD_K^2$.

**What is derived:** the first three terms. The displacement part drops the cap, spin and the change of density around each electron.

**What is not:** $\delta=1/(2N)$ was read off the residuals of the same checkpoint. The edge rule makes the series end smoothly at the first missing shell. It has the smaller error on eight older checkpoints of 21 to 42 electrons at $r_s$ 10 to 30, but still leaves .046 at 37 electrons, $r_s=30$.

**What it buys:** a neural run started from these shells caught up with one started from fitted shells after 24 steps, and beat a plain RPA start clearly (V-065). It does not beat the fitted shells. A start with no charge shells, or with a Gaussian alone, collapses under compression (F-090).

**In the code:** [first_balance.py balanced](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/first_balance.py#L10-L15), [first_edge.py raw](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/first_edge.py#L6-L25).
