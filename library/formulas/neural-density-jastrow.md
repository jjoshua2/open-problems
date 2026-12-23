---
title: Jastrow from a one-layer network on neighbor sums, with density triangles
origin: ours
source:
models: HEG2D
status: mismatch
checked_how: Claude, 2026-12-23: network Jastrow of PR 20 rebuilt from the formula to 1e-14. PR 17, 19, 20, 21 and 22 texts compared with code and checkpoints. PRs 19 and 21 say "no backflow", but the ordinary polynomial backflow is there and non-zero, only the neural one is missing. Their parameter counts of 96759 and 166144 include integer index tables. Trainable numbers: 3371 and 5080
code: capped-sjb-adapter-with-layers
experiments: E-091, V-024, F-095
added: 2026-12-23, Claude
---

$$
J_{NN}=\sum_i\sum_{h=1}^{64}a_h\tanh\Big(b_h+\sum_{q=1}^{12}w_{qh}Q_{iq}\Big),\qquad
Q_{i,(c,s)}=\sum_{j\in s,\,j\ne i}\frac12\exp\left[-\frac{(z_{ij}-z_c)^2}{2\omega_c^2}\right],\qquad z_{ij}=\frac N{\pi^2}\sum_a\sin^2\frac{\pi d_a}L
$$

$$
J_3=\sum_oc_o\sum_{(a,b,c)\in o}\mathrm{Re}\,\frac{\rho_a\rho_b\rho_c}{N^{3/2}},\qquad a+b+c=0
$$

**Symbols:** $z\to d^2/(\pi r_s^2)$ at short range. Centers $z_c$: 0.18, 0.55, 1.05, 1.8, 3, 5. Widths $\omega_c$: 0.23, 0.34, 0.5, 0.75, 1.1, 1.6. $s$ like or unlike spins. 896 numbers in $J_{NN}$. In $J_3$ the first two waves can be spin waves. $o$ runs over symmetry classes.

**It is not a two-body Jastrow,** as three PR texts call it. The $\tanh$ acts on a sum over neighbors, so it couples all electrons near $i$. That is the point of it.

| Entry | $J_{NN}$ | $J_3$ | Neural backflow | Trainable numbers |
|---|---|---|---|---|
| [#20](https://github.com/quantum-many-body-leaderboard/open-problems/pull/20), [#22](https://github.com/quantum-many-body-leaderboard/open-problems/pull/22) | yes | no | no | 945 |
| [#19](https://github.com/quantum-many-body-leaderboard/open-problems/pull/19) | yes | 2426 | no | 3371 |
| [#21](https://github.com/quantum-many-body-leaderboard/open-problems/pull/21) | yes | 4135 | no | 5080 |
| [#17](https://github.com/quantum-many-body-leaderboard/open-problems/pull/17) | yes | no | 54 numbers on fixed random features | 1007, plus 10 fixed switches |
| [#16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16) | no | no | no | 49 |

All of them keep the 16 polynomial backflow numbers. The [capped displacement term](capped-displacement-square.md) would be zero without them.

**Holds when:** smooth and periodic. $J_{NN}$ is bounded by $N\sum_h|a_h|$, which is a large number. $J_3$ is not bounded in practice.

**In the code:** [state_ext_nbf.py](https://github.com/jjoshua2/open-problems/blob/8d95d6e462a765877c80f000c2c5803e3f466b07/qmbl-heg2d-sjb/capped/state_ext_nbf.py#L165-L190).
