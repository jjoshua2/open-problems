---
title: Slater-Jastrow-backflow crystal on 64 bcc sites
origin: ours
source: drummond-2009, azadi-2022
models: HEG3D
status: checked
checked_how: Claude, 2026-12-23: PRs 148, 149, 156 and 159 share one identical state.py, read against their texts. Exchange, wrap and unlike-spin contact slope (0.5000) tested on 148 and 159. Two-sublattice order checked by hand
code: bcc64-crystal-state
experiments: E-114, F-045
added: 2026-12-23, Claude
---

$$
\Psi=e^{J}\prod_\sigma\det\Big[\sum_{T}e^{-\alpha|y_i-R^\sigma_j+T|^2}\Big],\qquad
J=\sum_{i<j}u_s(r_{ij})+\sum_{m=1}^{6}p^s_m\sum_{i<j}\sum_{G\in m/\pm}\cos G\cdot d_{ij}+\sum_{m=1}^{4}w_m\sum_i\sum_{K\in m/\pm}\cos K\cdot r_i
$$

**Symbols:** $R$ the 64 sites of a $4\times4\times4$ block of primitive bcc cells, $T$ 27 images around the nearest one, $\alpha$ one shared width in bohr$^{-2}$, $K=4G$ the reciprocal vectors of the crystal itself. $u$ and the backflow $\eta$ are the [base polynomials](sjb-base-state.md) in $t=r/L_c$, with $L_c$ equal to 0.99 of the radius of the largest sphere inside the Wigner-Seitz cell. 49 numbers: $8+8$, $8+8$, $6+6$, 4 and $\ln\alpha$.

**Antiferromagnetic order:** spin up where $i+j+k$ is even. In primitive coordinates this is exactly cube corners against cube centers.

**Start and result:** the harmonic start is $\alpha=\tfrac12r_s^{-3/2}$. The optimized orbitals are much wider:

| PR | $r_s$ | order | $\alpha$ fitted / start |
|---|---|---|---|
| [#148](https://github.com/quantum-many-body-leaderboard/open-problems/pull/148) | 80 | antiferro | 0.29 |
| [#149](https://github.com/quantum-many-body-leaderboard/open-problems/pull/149) | 90 | antiferro | 0.34 |
| [#156](https://github.com/quantum-many-body-leaderboard/open-problems/pull/156) | 100 | antiferro | 0.39 |
| [#159](https://github.com/quantum-many-body-leaderboard/open-problems/pull/159) | 80 | ferro | 0.33 |

The pair term takes over most of the localization. A start near a third of the harmonic value would save steps.

**Holds when:** the crystal is pinned to the cell, so the state is not translation invariant. That is allowed. It leaves an energy for the center of mass that [translation projection](translation-projected-energy.md) can remove.

**Watch out for:** in the ferromagnetic entry 22 of the 49 stored numbers belong to unlike pairs and do nothing. The like-spin contact slope is 0.24 and not 0.25, for the reason in [pair-cusp-with-backflow](pair-cusp-with-backflow.md).

**Our other crystal,** with cut-off Gaussians, a different pair factor and no backflow, is in [crystal-orbitals-and-pair-factor](crystal-orbitals-and-pair-factor.md).

**In the code:** [state.py of #148](https://github.com/jjoshua2/open-problems/blob/74b7f991ae92efe39185af9b1e5dd3e79b6429dc/qmbl-heg3d-bcc64-32-32-80/state.py#L47-L65) sites, [L151](https://github.com/jjoshua2/open-problems/blob/74b7f991ae92efe39185af9b1e5dd3e79b6429dc/qmbl-heg3d-bcc64-32-32-80/state.py#L151-L211) the state.
