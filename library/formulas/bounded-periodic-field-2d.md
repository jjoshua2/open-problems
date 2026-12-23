---
title: The 20-term periodic field with cap 1.5, as packaged in three 2D entries
origin: ours
source: kwon-1998
models: HEG2D
status: checked
checked_how: Claude, 2026-12-23: PR 45 and 47 texts compared with the code, formula and widths agree; wrap, translation, exchange and contact slopes tested on all three packaged states. In PR 43 the cap is active on ordinary draws, see below
code: bounded-field-states-2d, heg-cpu-sampler
experiments: E-094, E-093, V-101, V-019
added: 2026-12-23, Claude
---

$$
\log|\Psi|\mathrel{+}=C_{1.5}\Big(\sum_{w}\Big[c_1^w\!\!\sum_{i<j,\parallel}\!\!g_w+c_2^w\!\!\sum_{i<j,\nparallel}\!\!g_w+c_3^wZ_{pp}+c_4^wZ_{aa}+2c_5^wZ_{pa}\Big]+c_{21}A+c_{22}\Big)
$$

$$
C_a(v)=\frac v{[1+(v/a)^6]^{1/6}},\quad g_w=e^{-t/w^2},\quad t=\sum_a\frac{1-\cos kx_a}{k^2},\quad s_a=\frac{\sin kx_a}k,\quad
Z_{pp}=\sum_i\sum_{j\ne l\parallel}g_{ij}g_{il}\,s_{ij}\cdot s_{il}
$$

**Symbols:** lengths in $r_s$, $k=2\pi/L$, $w=0.48,0.68,0.95,1.35$. $Z_{aa}$ and $Z_{pa}$ are the sums with two unlike and with one like and one unlike neighbor. $A$ is the older layer of [angular](angular-neighbor-features-2d.md) and [four-electron](cross-width-and-four-electron-features-2d.md) features. $t\to x^2/2$ at short range, so $g_w$ has a Gaussian width of $\sqrt2\,w$ in distance.

**Holds when:** square cell. The field itself is infinitely smooth on the torus. The layer $A$ inside the cap is not, it has two continuous derivatives at $L/2$.

**The cap is real:** $|C_{1.5}|<1.5$, so the layer changes $|\Psi|^2$ by at most a factor $e^3$ either way.

**Recenter after every refit.** The constant $c_{22}$ should put ordinary configurations near zero. In [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43) the argument is $0.8\pm0.6$ over 24 draws of ours, and a quarter of them have a layer value above 1.2, where the cap already bends the fit. In [#45](https://github.com/quantum-many-body-leaderboard/open-problems/pull/45), [#47](https://github.com/quantum-many-body-leaderboard/open-problems/pull/47) this happens in 3 percent of the draws or less. Shifting $c_{22}$ in #43 costs nothing and gives the fitted terms their full effect.

**Polarized cells:** only 8 of the 20 terms exist ([#47](https://github.com/quantum-many-body-leaderboard/open-problems/pull/47)), and calling its angular layer spin-resolved has no meaning there.

**The 3D and sixth-order form** is on [its own page](unified-spin-charge-field-3d.md). The general idea is in [periodic-distance-and-gaussian-field](periodic-distance-and-gaussian-field.md).

**In the code:** [state.py of #45](https://github.com/jjoshua2/open-problems/blob/0a59166256203d34ff0f0f73daa18f78e3cedfd4/qmbl-heg2d-periodic-fields/state.py#L111-L137), [state.py of #43](https://github.com/jjoshua2/open-problems/blob/6b5e5ce13673d3b9ff8eaa7475fbf159d2411c4b/qmbl-heg2d-42b30-refit/state.py#L129-L152).
