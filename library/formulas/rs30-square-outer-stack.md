---
title: The stack of outer layers in the square entries at rs = 30
origin: ours
source:
models: HEG2D
status: checked
checked_how: Claude, 2026-12-23: PR 95, 141, 146 and 147 code read against their texts; wrap, translation, exchange and contact slopes tested on 95, 141 and 147
code: rs30-packaged-square-states, three-body-patch, mixed-outer-layer
experiments: V-012, V-093, V-089, E-097, E-118
added: 2026-12-23, Claude
---

$$
\log\Psi=\log\Psi_{\rm base}+\mathrm{asinh}\,[B_{30}+c\,T_G]+\ell^{(3)}[B_{20}]+\ell^{(2)}[B_{30}']+\mathrm{asinh}\,[B_{30}''+X]
$$

$$
X_{95}=c_GT_G+c_PT_P+\sum_bw_b\sum_{G\in b/\pm}\Big(\frac{|\rho_G|^2}N-1\Big),\qquad
X_{141}=\sum_{ab}W_{ab}T_{ab}+\text{same charge sum}+C
$$

$$
T_{ab}=\sum_i\sum_{j\ne l}f_a(x_{ij})f_b(x_{il})\,s_{ij}\cdot s_{il},\qquad f_G=e^{-2t_6},\quad f_R=2t_6e^{-2t_6},\quad f_P=\left(\frac{3.5}{1+2.5r}\right)^2\frac1r,\quad r=\sqrt{2t_6+\epsilon^2}
$$

**Symbols:** lengths in $r_s$. $B_{20},B_{30}$ are [the gated block](gated-pair-dipole-quadrupole-block.md) before its gate, with its own coefficients each time, $\ell^{(s)}$ the gate with scale $s$. $t_6$ and $s$ are the smooth periodic distance and its gradient, see [periodic-distance-and-gaussian-field](periodic-distance-and-gaussian-field.md). $T_a=T_{aa}$. $\epsilon=0.05$ in #95 and $0.30$ in #141. $C$ is the [crowding term](crowding-term.md) with $g=e^{-2t_6/1.5^2}$.

| Entry | Layers |
|---|---|
| [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95), 74 electrons | base and all four layers with $X_{95}$ |
| [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141), 114 electrons | base and all four layers with $X_{141}$ |
| [#146](https://github.com/quantum-many-body-leaderboard/open-problems/pull/146), [#147](https://github.com/quantum-many-body-leaderboard/open-problems/pull/147), 114 and 74 electrons | base and one $\ell^{(3)}[B_{20}]$ from the no-fit start |

**Holds when:** none of the four layers is bounded. $\mathrm{asinh}$ and $\ell$ grow like a logarithm. #146 and #147 call the gate a saturation, which it is not. The PR texts of #95 and #141 report that the full stack passed the [compression screen](compression-gate.md) as a whole. That is the only protection, so repeat it after any change.

**Watch out for:** a layer replaces an older outer layer or is fitted on top of everything before it. You can't take one layer out of the stack and keep its coefficients.

**In the code:** [state.py of #95](https://github.com/jjoshua2/open-problems/blob/b32df4cfd4311add9abeb2335fe654ba7eb54eb9/research/heg2d-ext30/submission-ext30/state.py#L21-L153), [state.py of #141](https://github.com/jjoshua2/open-problems/blob/00423fe7e3a3f188ba41baf820b65eace1799675/research/heg2d-crowd30/submission-crowd30/state.py#L120-L143).
