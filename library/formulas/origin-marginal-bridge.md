---
title: Bridge after eliminating the sampled translation origin
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-29. Discrete signed control, derivatives of the bridge and anchor reconstruction on both sizes.
code: projected-origin-mixture
experiments: Q-06
experiment_log: X-heg-range-direct
carries_to: HEG3D
carry_tried: no
added: 2026-12-29, Codex
---

Use the [parent-gradient guide](parent-gradient-mixture.md) at every possible origin of a crystal translation proposal. At fixed midpoint and displacement let $D_b$ be the unnormalized direct density through origin b, including its prior probability, displacement law and squared amplitude. Let $F_b$ be the guide multiplier there. Sum over origins **before** taking the ratio.

$$
a=\frac{\sum_b D_bF_b}{\sum_b D_b},\quad W=\frac{\rho}{\sum_b D_b}.
$$

Here $\rho$ is the signed physical product of endpoint amplitudes. The guided law relative to direct is $a/Z$ and the signed guide weight is $W/a$. On an equal mixture of independent laws fit $Z$ by solving $\overline u=1/2$ with $u=Z/(Z+a)$. Then use $\overline{uWA}/\overline{uW}$ for physical observable A. The root uses positive proposal masses. The physical ratio retains signs. Refit Z on each chain deletion, keeping each source's total mass fixed.

[Derivation including the influence correction](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/estimates.md) and [code](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/mixture.py). Applying this to B, the difference of two kinetic estimates, does not impose B=0. Preserve both primary and bridge estimates.
