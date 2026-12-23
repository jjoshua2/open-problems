---
title: Plane-wave Jastrow: one term, four normalizations in our codes
origin: ours
source: patunz-2026
models: HEG2D, HEG3D
status: checked
checked_how: Claude, 2026-12-23: identity checked by hand and against five codes. Unpacked bases of PRs 44, 49 to 52 and 65 equal the patunz checkpoint number for number, and the power sums of PR 44 were rebuilt from explicit sums to 1e-14
code: patunz-qmbl-heg2d, capped-sjb-adapter-with-layers, bounded-field-states-2d, rs30-packaged-square-states
experiments: V-023, V-020, E-111, E-025, F-030, V-058
added: 2026-12-23, Claude
---

$$
\sum_{i<j}\sum_{G\in m}\cos G\cdot d_{ij}=\tfrac12\sum_{G\in m}\left(|\rho_G|^2-N\right)=\sum_{G\in m/\pm}\left(|\rho_G|^2-N\right),\qquad \rho_G=\sum_ie^{iG\cdot r_i}
$$

The spin version replaces $\rho_G$ by $\rho^s_G=\sum_i\sigma_ie^{iG\cdot r_i}$, $\sigma=\pm1$.

**Symbols:** $m$ a shell of equal $|G|$, both signs of $G$. $m/\pm$ keeps one vector of every $\pm G$ pair.

**Converting a coefficient $p$ of the base state** (it multiplies the left side) to other files:

| Code | What the stored number multiplies | Conversion |
|---|---|---|
| patunz `p`, our `p` and `ps` (extended states) | left side | $p$ |
| `base[32:]` in the field states, `p[0:16]` in the 26-electron neural states | right side, half shell | $p$ |
| `spin_sf` in the pairing state of [#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42) | $\sum_{m/\pm}\lvert\rho^s_G\rvert^2/N$, constant kept | $Np$ |
| `charge` in the $r_s=30$ outer layers of [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95), [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) | $\sum_{m/\pm}(\lvert\rho_G\rvert^2/N-1)$ | $Np$ |

**Holds when:** you sum full shells. A factor of two between half and full shells has already cost us one transfer rule (V-058).

**Cost:** the right side needs $NG$ operations, the left $N^2G$. `state_ext_lean.py` uses the right side and matches the pair sum to 1e-11.

**Number of shells:** base 4, extended states 8 charge and 8 spin, 3D field 12 and 12, outer layers at $r_s=30$ from 25 to 33 bands. Compare by wavevector and not by shell index (F-030).

**A text that is off by a factor:** [#18](https://github.com/quantum-many-body-leaderboard/open-problems/pull/18) (withdrawn) writes the displacement term as $w\sum_i|y_i-x_i|^2$. The code uses $\tfrac12w$.

**In the code:** pair sum [state.py](https://github.com/patunz/qmbl-heg2d/blob/7ea9812f993ef36a26f9329a588ad6525f91a86e/state.py#L127-L131), power sum [state_ext_lean.py](https://github.com/jjoshua2/open-problems/blob/1d810b22e480b9a8439897133b33572df4f39a21/qmbl-heg2d-sjb/state_ext_lean.py#L140-L152).
