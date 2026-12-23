---
title: Occupied plane waves dressed by density waves, and collective backflow on higher shells
origin: ours
source: kwon-1998, holzmann-2003
models: HEG3D
status: mismatch
checked_how: Claude, 2026-12-23: the whole determinant of PR 65 (backflow, shell flow, dressing, pairing) rebuilt from this formula, agrees to 4e-14 with the right sign. Code of PRs 49, 50, 51, 52 and 65 read line by line, all five packaged states pass wrap, translation, exchange and unlike-spin contact tests. PR 50 lists collective backflow on higher shells as part of the state, but its six node_ext numbers are all exactly zero
code: moved-node-packaged-states-3d, moved-node-evaluators
experiments: V-098, V-097, V-099, V-096, E-113, F-106, F-128
added: 2026-12-23, Claude
---

$$
\varphi_q(i)=e^{iq\cdot y_i}\Big\{1+\sum_{G^2\le4}\big[M^c_G(i)\,(W_{Gq}(c_{19}+c_{20}Q_{Gq})+c_{22}P_{Gq})+M^s_G(i)\,c_{21}W_{Gq}Q_{Gq}\big]\Big\}
$$

$$
M^a_G(i)=a_i\sum_{j\ne i}a_j\,e^{iG\cdot(x_i-x_j)},\qquad W_{Gq}=\frac{e^{-0.06\,k^2G^2}}{0.4+k^2\left(\tfrac12G^2+G\cdot q\right)}
$$

$$
y_i\mathrel{+}=\sum_{m\in\{2,3,5\}}\sum_a c_{a,m}\,a_i\sum_ja_j\sum_{G\in m/\pm}kG\,\sin kG\cdot(x_i-x_j)
$$

**Symbols:** positions in $r_s$, $k=2\pi/L$. In $W$, $Q$ and $P$, and in the shell labels, $G$ and $q$ are integer vectors. $a=1$ for charge, $a=\sigma$ for spin. $q$ is one of the 7 occupied vectors. $Q=1$ if $q+G$ is empty, else 0. $P=1$ for $G^2=1$, $G\perp q$ and $q+G$ empty. The dressing uses the original $x$, the phase uses the backflow $y$.

**Where $W$ comes from:** the energy denominator of moving one electron from $q$ to $q+G$, softened by a constant and a Gaussian. Three numbers then dress all occupied orbitals.

**The pairing matrix** built from these orbitals is $\mathrm{Re}\sum_q\varphi_q(i)\varphi_q^*(j)$ plus three undressed empty shells, see [moved-node-backflow-and-pairing](moved-node-backflow-and-pairing.md).

**What each entry really contains**

| PR | $r_s$ | 23 node numbers | 6 shell-flow numbers | density triangles |
|---|---|---|---|---|
| [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) | 30 | fitted | not in the code | no |
| [#51](https://github.com/quantum-many-body-leaderboard/open-problems/pull/51) | 40 | fitted | fitted | 28 charge, 12 of 46 spin |
| [#50](https://github.com/quantum-many-body-leaderboard/open-problems/pull/50) | 60 | fitted | **all zero, although the title and text list them** | 28 charge, 46 spin |
| [#49](https://github.com/quantum-many-body-leaderboard/open-problems/pull/49) | 70 | **all zero**, as its text says | all zero | 28 charge, 46 spin |
| [#65](https://github.com/quantum-many-body-leaderboard/open-problems/pull/65) | 90 | fitted | fitted | 28 charge |

So #49 has the nodes of the plain base state. Adding fitted node numbers there is a cheap thing to try.

**In the code:** dressing [state.py of #49](https://github.com/jjoshua2/open-problems/blob/bf9afddf8ae4546f84b9b05306a7fc789b2e86bd/qmbl-heg3d-beyond-modes/state.py#L98-L107), modes and sum [L213](https://github.com/jjoshua2/open-problems/blob/bf9afddf8ae4546f84b9b05306a7fc789b2e86bd/qmbl-heg3d-beyond-modes/state.py#L213-L240), shell flow [L146](https://github.com/jjoshua2/open-problems/blob/bf9afddf8ae4546f84b9b05306a7fc789b2e86bd/qmbl-heg3d-beyond-modes/state.py#L146-L152).
