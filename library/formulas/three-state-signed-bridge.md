---
title: Compare a nodal update with a smooth amplitude update using two signed sampling banks
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex tested signed circle quadrature, a smooth multiplier with known energy, gain covariance identities and a finite-difference influence derivative, then measured paired gains on eight 128/31 bank pairs by 2026-12-27.
code: cross-three-state-bridge
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-cross-motion
added: 2026-12-27, Codex
---

Use independent direct banks of real states $A$ and $B$ with different nodes. A third state $M=e^J A$ has a smooth positive multiplier that commutes with translation projection. Let $\langle\cdot\rangle$ give each source half the mass. For model $j=A,B$, let $d_j$ be the unnormalized sampling density including anchor and shift, $Z_j$ its integral and $W_j$ its conditional signed projection weight. For a homogeneous fluid $d_j=\psi_j^2$ and $W_j=1$. For the crystal compute both $d_j$ and $W_j$ under the [bounded translation law](bounded-translation-anchors.md). The two models may use different wrapped Gaussian widths.

Solve the [two-sided bridge](signed-projection-bridge.md) equation $\langle p_B\rangle=1/2$ for $u=\log(Z_B/Z_A)$, with $p_B=d_B/(d_B+e^u d_A)$ and $p_A=1-p_B$. For each state form a ratio $E_j=\langle w_j e_j\rangle/\langle w_j\rangle$ using

$$
 (w_A,w_B,w_M)=(2p_AW_A,\ 2p_BW_B,\ 2p_AW_A e^{2J}),
 \quad (e_A,e_B,e_M)=(E_{A,L},E_{B,L},E_{A,L}+K|\nabla J|^2).
$$

$E_{j,L}$ is local energy averaged over the two endpoints for projection. $K=10^6/(2Nr_s^2)$ in µHa/e for $N$ electrons with coordinates in units of $r_s$. The [positive-factor identity](reweighted-energy-identity.md) applies to both endpoints because $J$ is invariant under common translation and products are periodic. It applies only to the step from $A$ to $M$.

Refit $u$ on every chain deletion, keeping source masses fixed. For long-run variance, define $H=w_M(e_M-E_M)/\langle w_M\rangle$. Since $\partial_u\log p_A=p_B$, the influence of $E_M$ is

$$
 H+\langle Hp_B\rangle\,\frac{p_B-1/2}{\langle p_Ap_B\rangle}.
$$

Center separately within each source. Gains $E_A-E_B$, $E_A-E_M$ and $E_M-E_B$ have singular joint covariance because the first equals the sum of the others. Positive gains favor the second state of each difference. A contrast with $M$ can include scalar compensation and a different step size.

[Normalizer](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/bridge.py#L32-L96), [third ratio and influence](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/three.py#L148-L201) and [signed tests](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/three.py#L325-L376) on `codex/heg-cross-motion`. The [circle check](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/threeCheck.json) reproduced the kinetic price $a^2/(2+a^2)$ for $1+a\cos x$, $a=.35$, $K=1$. The amplitude influence agreed with finite differences within $10^{-12}$.

For [Cross, Flex and Amp at 128/31](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/flex_result.json), the scalar step saved .145 ± .003 µHa/e in the fluid and .148 ± .004 in the crystal. The paired extra saving from Flex was .079 ± .009 and .176 ± .020 respectively. The crystal gained .100 ± .023 more than the fluid in the full update, conditional on the fits. This comparison includes scalar compensation, and the [audit](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/flex_result.md) retains individual balance, time and start warnings. Its precision does not carry over to the absolute phase gap.

**Other problems**

Our inference for HEG3D needs a validated signed shift cell, overlapping source distributions and a third state with finite reweighting variance under the combined law. A third distinct nodal family merits a separate sampled bank.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).
