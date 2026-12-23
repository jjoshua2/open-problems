---
title: Four- and five-electron terms at pair cost
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: all contractions against explicit sums over distinct neighbors, and the ideal ring rule over all 64 spin patterns tested numerically by Claude, 2026-12-23; closed form for beta reproduces the three tabulated lattice values
code: star-contractions
experiments: V-017, V-016, V-095, V-082, E-107, E-106, E-022, E-021, V-018, F-025, F-123, F-124, F-126, F-020
added: 2026-12-23, Claude
---

$$
D_0=\sum_i(M^3-3MW+2Q),\qquad D_1=\sum_i\Big[M\Big(|A|^2-\sum_j|b_j|^2\Big)-2A\cdot B+2\sum_jw_j|b_j|^2\Big]
$$

Per center $i$: $M=\sum_jw_j$, $W=\sum_jw_j^2$, $Q=\sum_jw_j^3$, $b_j=w_j\hat r_{ij}$, $A=\sum_jb_j$, $B=\sum_jw_jb_j$. $D_0$ is the sum of $w_jw_kw_l$ and $D_1$ the sum of $w_l\,b_j\cdot b_k$ over ordered, mutually different neighbors. For any vector or tensor $X_j$ and $p$ spectators:

$$
p!\,[t^p]\ \prod_j(1+tw_j)\left[\Big|\sum_j\frac{X_j}{1+tw_j}\Big|^2-\sum_j\frac{|X_j|^2}{(1+tw_j)^2}\right]
$$

**Symbols:** $w_j$ is a smooth neighbor weight that peaks near the first shell, $\hat r_{ij}$ the unit pair vector. $[t^p]$ takes the coefficient of $t^p$. In a small cell add up all periodic images of one electron first. For spin versions multiply $w_j$ or $X_j$ by $\sigma_i\sigma_j$.

**On a perfect shell** of $z$ equal neighbors with $\sum\hat r=0$, $D_1/D_0=-1/(z-1)$. So the radial part cancels in $D_1+\beta D_0$. The kinetic choice is $\beta=-\langle\nabla D_1\cdot\nabla D_0\rangle/\langle|\nabla D_0|^2\rangle$. The value $1/6$ used at 74/30 is a rounded fit to that one cell and does not transfer as a constant (E-022, F-126).

**Holds when:** strength and center are refitted on the target. On a six-ring with $p$ like spins the signed quadrupole equals $24\,\mathrm{sign}(p-3)$ if the two minority sites are opposite and 0 otherwise, for $p=2,4$. That makes it a clean probe of straight spin pairs.

**In the code:** [shells/star.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/shells/star.py#L3-L36), C++ with first derivatives [shells/moments.cpp](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/shells/moments.cpp).
