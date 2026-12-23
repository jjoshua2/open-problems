---
title: The fixed motion and amplitude layer in our size-transfer entries, with its number p
origin: ours
source: holzmann-2003, taddei-2015
models: HEG2D
status: mismatch
checked_how: Claude, 2026-12-23: the formula rebuilt from scratch with another Ewald splitting equals the code on PR 57 with p = 2 and on PRs 97 and 158 with p = 1.5 to 1e-11 (up to one constant), and does not with the rule value. 21 packaged state.py files compared with the rule p = 1 + rs/20. Two use 1.5 whatever the density: PR 97 (rs 5, rule 1.25), state.py lines 212, 216 and 242, and PR 158 (rs 50, rule 3.5), lines 220, 224 and 250. Exchange, wrap, translation and contact slope tested on PRs 26, 53, 55 and 93
code: packaged-layer-states-2d, mapped-state-adapter, gaussian-profile-state
experiments: V-046, V-050, V-059, E-044, E-045, E-067, E-071, F-048, F-061
added: 2026-12-23, Claude
---

$$
\log|\Psi'|(y)=\log|\Psi_0|(x)+W(x)+F_f(x)-U(x)+p\,P(x)-\frac{L^2|D(x)|^2}{2\tau p}+U(y),\qquad y=x\ \text{after 8 steps}\ x\leftarrow x+\tfrac18D(x)
$$

$$
P=-\tau V_{\rm soft},\qquad W=-p\tau\sum_{i<j}\frac1r\left[\mathrm{erf}\frac r{4\sqrt{p\tau}}-\mathrm{erf}\frac r{4\sqrt\tau}\right],\qquad U=\sum_{i<j}\gamma_{ij}\,d\,e^{-(4d/r_s)^2},\qquad \tau=18.96989\left(\frac{r_s}{50}\right)^{3/2}
$$

**Symbols:** $D$ the fixed six-Gaussian pair field with $L$-scaled coordinates (same widths as in [the flow of #42](four-step-gaussian-flow-backflow.md), one set of strengths for all pairs), $V_{\rm soft}$ the periodic Coulomb energy with a core of $4\sqrt\tau$ (the code drops a constant), $F_f$ the [Gaussian wavelength correction](gaussian-wavelength-profile.md), $\gamma=1/3$ or $1$, $d$ the smooth periodic distance. Meant rule: $p=1+r_s/20$. Where the pieces come from: [imaginary-time-displacement-amplitude](imaginary-time-displacement-amplitude.md) and [reciprocal-outer-rule](reciprocal-outer-rule.md).

**What the entries use**

| Entries | $p$ in the code | Rule | Profile $f$ |
|---|---|---|---|
| [#53](https://github.com/quantum-many-body-leaderboard/open-problems/pull/53), [#54](https://github.com/quantum-many-body-leaderboard/open-problems/pull/54), [#63](https://github.com/quantum-many-body-leaderboard/open-problems/pull/63) ($r_s=10$, polarized) | 1.5 | 1.5 | $x$ |
| [#55](https://github.com/quantum-many-body-leaderboard/open-problems/pull/55), [#56](https://github.com/quantum-many-body-leaderboard/open-problems/pull/56) ($r_s=10$, balanced) | 1.5 | 1.5 | $x(1-x/3)$ |
| [#93](https://github.com/quantum-many-body-leaderboard/open-problems/pull/93) ($r_s=10$, 42 electrons) | 1.5 | 1.5 | $\tfrac12(F_x-W)$, sign and factor chosen by a scan |
| [#57](https://github.com/quantum-many-body-leaderboard/open-problems/pull/57), [#98](https://github.com/quantum-many-body-leaderboard/open-problems/pull/98) ($r_s=20$, balanced, #98 applies the layer twice) | 2 | 2 | $x(1-x/3)$ |
| [#96](https://github.com/quantum-many-body-leaderboard/open-problems/pull/96), [#110](https://github.com/quantum-many-body-leaderboard/open-problems/pull/110), [#111](https://github.com/quantum-many-body-leaderboard/open-problems/pull/111), [#113](https://github.com/quantum-many-body-leaderboard/open-problems/pull/113), [#114](https://github.com/quantum-many-body-leaderboard/open-problems/pull/114), [#115](https://github.com/quantum-many-body-leaderboard/open-problems/pull/115), [#116](https://github.com/quantum-many-body-leaderboard/open-problems/pull/116), [#151](https://github.com/quantum-many-body-leaderboard/open-problems/pull/151) (polarized, $r_s$ 5 to 40) | $1+r_s/20$ | same | $x$ |
| [#92](https://github.com/quantum-many-body-leaderboard/open-problems/pull/92) ($r_s=5$), [#152](https://github.com/quantum-many-body-leaderboard/open-problems/pull/152) ($r_s=30$), balanced | 1.25, 2.5 | same | $x(1-x/3)$ |
| **[#97](https://github.com/quantum-many-body-leaderboard/open-problems/pull/97) ($r_s=5$, 114 electrons)** | **1.5** | **1.25** | $x(1-x/3)$ |
| **[#158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158) ($r_s=50$, 114 electrons)** | **1.5** | **3.5** | $x(1-x/3)$ |
| [#26](https://github.com/quantum-many-body-leaderboard/open-problems/pull/26) ($r_s=40$, 21 electrons) | 3 | 3 | no $W$, $F$ or $U$ |

**What the mismatch means:** both files look like copies of the 114-electron state at $r_s=10$, where 1.5 is right. The states are valid and their energies belong to the state as packaged. #158 says $p=1.5$ in its docstring but not in the PR text, #97 says nothing. At $r_s=50$ the interaction part is 2.3 times weaker and the motion cost 2.3 times stronger than the rule asks for. A paired test of $p=3.5$ on the 114-electron cell at $r_s=50$ needs no new optimization and is worth doing first. We have not measured it.

**Also in the files:** #55, #56, #93 and #97 carry a docstring about 42 electrons, and #55, #56, #57, #97 and similar files define `log_change` twice. Only the second one counts.

**Holds when:** the map can be inverted (each step must be a contraction). `recover` returns NaN if it is not. The Jacobian of the map is not part of $\Psi'$, which is allowed.

**In the code:** [#53](https://github.com/jjoshua2/open-problems/blob/2a219a3529198a321fb6f8c30f25af5ebf4d320a/research/heg2d-rs50/neural/HEG2D-size/submission-3710/state.py#L200-L275), wrong $p$ in [#97](https://github.com/jjoshua2/open-problems/blob/09758985f267f6a32ad7aebe502720c79f0abe02/research/heg2d-rs50/neural/HEG2D-size/submission-114b5/state.py#L212-L216) and [#158](https://github.com/jjoshua2/open-problems/blob/502db22963ef81f17d0823bab322c5acc7238af8/research/heg2d-ladder/submission-114b50/state.py#L220-L224), layer applied twice in [#98](https://github.com/jjoshua2/open-problems/blob/048978cdddf2250dfac5bf211c35781b13f07e21/research/heg2d-rs50/neural/HEG2D-size/submission-74b20-layer2/state.py#L273-L281).

**Measured on 2026-12-23 ([N-07](../../log/2026-12-23-N-07-CLAUDE.md)):** at rs 50, 114 electrons, p = 3.5 is 21.0 ± 0.7 µHa per electron below 1.5, and 4 is 1.0 ± 0.2 below 3.5. At rs 5 the rule's 1.25 is 3.5 ± 1.7 above 1.5, and p hardly matters. Refitting the strengths together with the pair, shell and backflow numbers gains far more than any single p.

**Changes**
- 2026-12-23, Claude: added the measurement above.
