---
title: Checking relative normalization of two signed translation samplers
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-26. Tested periodic quadrature and the common-coordinate crystal estimates at both 128/31 twists.
code: projected-density-response
experiments:
experiment_log: X-heg-guide31
carries_to: HEG3D
carry_tried: no
added: 2026-12-26, Codex
---

For a 2D shift cell C and wrapped Gaussian standard deviation $\sigma$, the sum of unnormalized Gaussian images integrates to $b=2\pi\sigma^2/|\det C|$ in normalized uniform measure. A conventional proposal uses this sum and multiplies its uniform term by b. Its inverse weight $w_o$ is therefore scaled by $1/b$. The [bounded proposal](bounded-translation-anchors.md) uses a normalized density and gives weight w. On common pinned draws, two population means vanish,
$$
 \langle w-bw_o\rangle=0,\qquad
 \langle w(E-e_*)-bw_o(E_o-e_*)\rangle=0.
$$
Use the endpoint energy of the matching sampler for each term and a common fixed offset $e_*$ near the mean. Delete whole chains jointly. This checks the relative signed normalization even if an erroneous constant cancels from a ratio. It cannot detect errors shared by both estimators. Our inference for d dimensions replaces the numerator of b by $(2\pi\sigma^2)^{d/2}$.

[Implementation](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/report31.py) · [Test](https://github.com/jjoshua2/open-problems/blob/988dbc1d6747db8c4893ab3509b3b32319b6e96c/research/heg-periodic-fields/guide31/control.py) · [Experiment](../../log/2026-12-26-X-heg-guide31-Codex.md)
