# O-45: constrain unresolved coupled modes directly (research only)

Library search before starting: shrinkage/trust/alternating/modes in FAILED.md,
OVERTAKEN.md, EXPERIMENTS.md and library/INDEX.md. Prior mixed results E-150
(global noise shrinkage won 14/24), E-151 (cap-first lost ~1.16 uHa/e early),
E-152 (joint vs alternating). No library page existed for per-mode constraint;
added `library/formulas/per-mode-snr-step-constraint.md` on research-index.

## Derivation
Quadratic model in Hessian eigenmodes: E = 1/2 sum_i lam_i (th_i-th*_i)^2,
gradient g_i, noisy estimate ghat_i = g_i + eps_i, Var(eps_i)=sig_i^2.
Step d_i = -alpha_i ghat_i/lam_i. Expected gain per mode, w_i=g_i^2/lam_i,
SNR_i=g_i^2/sig_i^2:  Gain_i = alpha_i w_i - 1/2 alpha_i^2 w_i (1+1/SNR_i).
Optimal alpha_i* = SNR_i/(1+SNR_i) (Wiener). Global alpha is optimal only if
SNR is homogeneous. Plug-in alpha_i = max(ghat_i^2-sig_i^2,0)/ghat_i^2.

## Synthetic test (own code, test_modes.py / test_modes2.py / test_blend.py)
40 modes, lam logspace(2,-2), gain as fraction of ideal noiseless gain.
Noise sd = sqrt(lam) (VMC-like; results2.json), 2000-4000 trials:
- early (SNR 100/4/0.25): per-mode oracle 0.967, plug-in 0.942, global oracle 0.932, global plug-in 0.931
- mixed (SNR logspace 100..0.1): oracle 0.958, global 0.939, plug-in 0.936
- late (SNR=1 all): oracle per-mode 0.499 = global 0.503, plug-in collapses to 0.140
Adaptive blend alpha=(1-beta) a_global + beta alpha_plugin, beta from excess
variance of x_i=ghat_i^2/sig_i^2 over chi-square noise variance
2(1+2 SNRhat_i): beta=0.95/0.90/0.03 early/mixed/late, gains
0.942 / 0.937 / 0.462 -- wins early, ties mixed, avoids late collapse.

## Negative / boundary
If gradient-noise sd is constant across modes (results.json), small-curvature
modes dominate w_i and plug-in alpha occasionally ~1 there is catastrophic
(gain -0.77 early). Per-mode constraint is only safe when sig_i^2/lam_i is
bounded (noise ~ sqrt(curvature)) or with an energy-norm cap; cap alone
(global_cap 0.216 early) throws away resolved-mode gain, as E-151 found.
Curvature noise 0.7 in log lam destroys all variants.

## Next
Apply adaptive blend to stored joint updates (E-150's 24 updates) where
per-mode gradient noise can be estimated from chain splits; check sig_i^2/lam_i
boundedness there first. Not tested on a real wavefunction here.
