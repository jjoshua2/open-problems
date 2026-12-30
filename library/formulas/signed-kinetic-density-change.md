---
title: Signed kinetic control across density and translation laws
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-30. Exact signed three-translation example, sign corruption, eight two-bank replays, normalization derivative and endpoint checks.
code: density-translation-replay
experiments: Q-06
experiment_log: X-heg-dilation33
carries_to: HEG3D
carry_tried: no
added: 2026-12-30, Codex
---

Use the same scaled cell, particle number and twists. [Dilate](frozen-density-dilation.md) A from radius $r$ to $s$ without changing the scaled state. Let B have the relaxed parent at $s$. Compare both at $H(s)$ in µHa per electron. Multiply the old kinetic term by $(r/s)^2$ and potential by $r/s$.

For the [signed projection](signed-projection-bridge.md) let $D_j$ be the positive sampling density of the midpoint and relative translation, summing over [all possible origins](origin-marginal-bridge.md) with **each state's own** shift law and bare gradient guide. With one independent bank per state and fixed equal masses, fit $u=\log(Z_B/Z_A)$ by requiring the mixture mean of $p_B=\mathrm{logistic}(\log D_B-\log D_A-u)$ to be one half. Set $p_A=1-p_B$. For each endpoint $k=L,R$ take $a_{jk}=\psi_{jk}/\sqrt{D_j}$ including its sign. With $d_j=\langle2p_j a_{jL}a_{jR}\rangle$ use

$$
C=\frac{\langle\sqrt{p_Ap_B}
[a_{AL}a_{BR}(T_{AL}-T_{BR})+a_{AR}a_{BL}(T_{AR}-T_{BL})]\rangle}
{\sqrt{d_A d_B}}.
$$

$T_{jk}$ is the local kinetic energy at radius $s$. The common potential cancels. Self-adjointness on the common twisted domain makes this null in the population. The direct bridge gain is $E_A-E_B$. Also report the diagnostic gain minus $C$ when the fixed relative phase aligns the states. Check the overlap and all source signs. Refit the root and both signed norms after deleting each whole chain. [Derivation and influence](https://github.com/jjoshua2/open-problems/blob/19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4/research/heg-periodic-fields/dilation33/bridge.md) include the root uncertainty. Unlike a smooth amplitude adjustment, both determinants may change nodes.

The [discrete example](https://github.com/jjoshua2/open-problems/blob/19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4/research/heg-periodic-fields/dilation33/data/discrete.json) recovers 11/9. Dropping signs makes the raw gain −2.930. In the polarized 128-cell replay from 32 to 33 the fluid-minus-crystal difference of relaxation savings was .066 ± .077 raw or .060 ± .036 with the control. These estimates use the same observations. Preserve the 64 fluid kinetic warnings and 128 time split. Transfer to 3D is our inference and would require a compatible full signed translation projector and 3D proposal.
