---
title: One capped field with 57 numbers for the 14-electron cubic cell
origin: ours
source: kwon-1998
models: HEG3D
status: checked
checked_how: Claude, 2026-12-23: every term of PR 44 rebuilt from explicit pair, triple and shell sums; total agrees with state.py to 6e-15. Text and parameter count (36 + 57 = 93) agree with the file
code: moved-node-evaluators, moved-node-packaged-states-3d
experiments: V-084, V-085, E-111, V-100
added: 2026-12-23, Claude
---

$$
\log|\Psi|\mathrel{+}=C_6\Big(\sum_{w}\sum_{c}v\,\{P,\ Z^{(1)},\ Z^{(2)}\}+\sum_{m=1}^{12}\big[a_m\!\!\sum_{G\in m/\pm}\!\!(|\rho_G|^2-N)+b_m\!\!\sum_{G\in m/\pm}\!\!(|\rho^s_G|^2-N)\big]+v_0\Big)
$$

$$
P=\sum_{i<j}g_w,\qquad Z^{(1)}=\sum_i\sum_{j\ne l}g_{ij}g_{il}\,(s_{ij}\cdot s_{il}),\qquad
Z^{(2)}=\sum_i\sum_{j\ne l}g_{ij}g_{il}\Big[(s_{ij}\cdot s_{il})^2-\tfrac13s_{ij}^2s_{il}^2\Big]
$$

$$
g_w=e^{-t_6/w^2},\qquad t_6=\frac1{k^2}\sum_a\Big(v_a+\frac{v_a^2}6+\frac{2v_a^3}{45}\Big),\quad v_a=1-\cos kx_a,\qquad s=\nabla t_6
$$

**Symbols:** lengths in $r_s$, $w=0.48,0.68,0.95,1.35$. $P$ exists for like and unlike pairs (2), $Z^{(1)}$ and $Z^{(2)}$ for like-like, unlike-unlike and mixed neighbors (3 each, the mixed one counted twice). So $8\times4=32$ local, 12 charge, 12 spin and one constant. Shells have squared index 1 to 13 without 7.

**Holds when:** 14 electrons, 7 per spin, simple cubic. The cap is 6 and not 1.5 because the argument itself is of order 10 there: it was $-8.3$ on a random configuration.

**Weights:** the base is the patunz file unchanged. Between densities interpolate the numbers linearly in $r_s$. Scaling one density's numbers by a power is far worse (F-107).

**In the code:** [unified/state.py](https://github.com/jjoshua2/open-problems/blob/2b35a02f60e3c9f1086bf819e5302105bf46fd71/research/heg-periodic-fields/unified/state.py#L27-L79).
