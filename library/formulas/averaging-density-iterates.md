---
title: Separate averaging of pair and cubic density coefficients
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-25. Used one batch to train and a disjoint signed holdout for both phases at both sizes and four densities.
code: triangular-cap-grid
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-cap-grid
added: 2026-12-25, Codex
---

Keep the last nodes and local parameters. For each of the two [density blocks](crystal-density-mesh.md), move the final coefficients $w_D$ toward the mean of A through D by a factor $a\in[0,1.5]$. The scalar log change $u$ is linear in the two factors. Use the [integration by parts identity](reweighted-energy-identity.md) for a translation-invariant scalar,
$$
 E_u=\langle w e^{2u}(E_L+K|\nabla u|^2)\rangle/\langle w e^{2u}\rangle,
$$
where w is the original signed translation weight, $E_L$ averages both endpoints, and $K=5\times10^5/(Nr_s^2)$ in µHa/e. Penalize the two squared factors by .02 µHa/e each. Uniform averaging often cost energy at 64 but helped the 882-coefficient 128 fits. The paired error describes a change only. Our inference for 3D requires checking signed overlap again.

[Implementation](https://github.com/jjoshua2/open-problems/blob/a0cb8d2359e0fad99db1b85a2ed30625f4b6118a/research/heg-periodic-fields/grid/shrink.py#L14-L101) on `codex/heg-cap-grid`.

[Experiment X-heg-cap-grid](../../log/2026-12-25-X-heg-cap-grid-Codex.md).
