---
title: Per-mode SNR constraint for a noisy quadratic step, with adaptive global blend
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: derived and tested numerically on synthetic 40-mode quadratic, Muse 2026-12-23 (O-45)
code:
experiments: O-45, E-150, E-151, E-152
carries_to: Hubbard, tJ
carry_tried: no
added: 2026-12-23, Muse
---

$$
\mathrm{Gain}_i(\alpha_i)=\alpha_i w_i-\tfrac12\alpha_i^2 w_i(1+1/\mathrm{SNR}_i),\quad
\alpha_i^*=\frac{\mathrm{SNR}_i}{1+\mathrm{SNR}_i},\quad
\hat\alpha_i=\frac{\max(\hat g_i^2-\sigma_i^2,0)}{\hat g_i^2}
$$

**Symbols:** Hessian eigenmode $i$ with curvature $\lambda_i$, true gradient $g_i$, noisy estimate $\hat g_i=g_i+\epsilon_i$, $\mathrm{Var}(\epsilon_i)=\sigma_i^2$, $w_i=g_i^2/\lambda_i$, $\mathrm{SNR}_i=g_i^2/\sigma_i^2$. Step $d_i=-\alpha_i\hat g_i/\lambda_i$. Gain is expected energy decrease.

**Holds when:** quadratic model, known curvature, independent gradient noise. Global $\alpha$ is optimal only for homogeneous SNR. Plug-in $\hat\alpha_i$ collapses when SNR is homogeneous (estimating it per mode adds noise: gain fraction 0.140 vs 0.503 global at SNR=1) and is catastrophic if $\sigma_i^2/\lambda_i$ is unbounded (constant $\sigma_i$, small $\lambda_i$). Adaptive blend $\alpha=(1-\beta)a_{\rm global}+\beta\hat\alpha_i$ with $\beta$ from excess variance of $x_i=\hat g_i^2/\sigma_i^2$ over $2(1+2\widehat{\mathrm{SNR}}_i)$: synthetic gains 0.942/0.937/0.462 (early/mixed/late) vs global 0.932/0.939/0.471, per-mode oracle 0.967/0.958/0.499.

**In the code:** branch `o45-mode-constraint-muse` at `32144049c33a08ae00eee549859c781a2f6fd3a6`, `research/o45-mode-constraint/` (test_blend.py, results_blend.json). Research only; not tested on a real wavefunction. Next: E-150's stored updates, after checking $\sigma_i^2/\lambda_i$ boundedness from chain splits.

**Other problems** (our inference, not tested): any SR/linear-method step with heterogeneous mode SNR (Hubbard, tJ); needs per-mode gradient-noise estimates.
