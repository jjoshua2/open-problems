---
title: Three-electron angular features in 3D from solid harmonics
origin: ours
source: kwon-1998, holzmann-2003
models: HEG3D
status: checked
checked_how: Claude, 2026-12-23: addition theorem tested numerically for l = 1 to 4, features read against the PR texts. PRs 100 and 121 describe the envelope without its short-range damping factor, the code and PRs 112 and 124 have it
code: solid-harmonic-three-body-states-3d
experiments: E-112, F-130
added: 2026-12-23, Claude
---

$$
S_{l,w}=-\frac1N\sum_i\sum_{j\ne k}g_w(r_{ij})\,g_w(r_{ik})\left(\frac{r_{ij}r_{ik}}{w^2}\right)^lP_l(\cos\theta_{jik})
=-\frac1N\sum_i\left[\sum_m\Big(\sum_{j}t^{lm}_{ij}\Big)^2-\sum_{j,m}(t^{lm}_{ij})^2\right]
$$

$$
g_w(r)=\left(1-e^{-r^2/2r_0^2}\right)^2e^{-r^2/2w^2}\left(1-\frac{r^2}{L_c^2}\right)^3\ (r<L_c),\qquad t^{lm}_{ij}=g_w(r_{ij})\,\frac{R_{lm}(d_{ij})}{w^l}
$$

**Symbols:** $l=1,\dots,4$, $w=0.55,0.75,0.95\,L_c$, $r_0=0.30\,L_c$, $P_l$ Legendre polynomials, $R_{lm}$ real solid harmonics with $\sum_mR_{lm}(a)R_{lm}(b)=|a|^l|b|^lP_l$. Twelve coefficients, blind to spin.

**Holds when:** periodic with two continuous derivatives. No change of nodes or contact slopes.

**Different from the 2D version in a way that matters for transfer:** the [2D widths](angular-neighbor-features-2d.md) are multiples of $r_s$, these are multiples of the cell. At 162 electrons $w$ runs from $2.4$ to $4.2\,r_s$, and the damping removes everything closer than about $1.3\,r_s$. So the features look at the second shell and beyond, and a coefficient fitted at one $N$ has no reason to fit another.

**Where it was kept**

| Coefficients | Entries |
|---|---|
| fitted | [#100](https://github.com/quantum-many-body-leaderboard/open-problems/pull/100), [#112](https://github.com/quantum-many-body-leaderboard/open-problems/pull/112), [#121](https://github.com/quantum-many-body-leaderboard/open-problems/pull/121), [#129](https://github.com/quantum-many-body-leaderboard/open-problems/pull/129) ($r_s$ 10 and 20) |
| screened and set to zero | [#120](https://github.com/quantum-many-body-leaderboard/open-problems/pull/120), [#124](https://github.com/quantum-many-body-leaderboard/open-problems/pull/124) ($r_s=2$) |
| zero in the file | [#99](https://github.com/quantum-many-body-leaderboard/open-problems/pull/99), [#125](https://github.com/quantum-many-body-leaderboard/open-problems/pull/125) |
| not in the code | [#126](https://github.com/quantum-many-body-leaderboard/open-problems/pull/126), [#127](https://github.com/quantum-many-body-leaderboard/open-problems/pull/127), [#128](https://github.com/quantum-many-body-leaderboard/open-problems/pull/128), [#140](https://github.com/quantum-many-body-leaderboard/open-problems/pull/140), [#145](https://github.com/quantum-many-body-leaderboard/open-problems/pull/145) |

The gains are in those PR texts. Only the 14-electron work has an experiment ID (E-112). It also has a version split by spin, 36 numbers, which the larger cells have not tried.

**Not tried yet:** widths in units of $r_s$.

**In the code:** [state.py of #112](https://github.com/jjoshua2/open-problems/blob/455f15764fe8195c9060c03ee3fd2bf79cd2f9da/research/heg3d-sc66/submission-sc66b20/state.py#L76-L148).
