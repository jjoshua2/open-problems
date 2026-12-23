# O-14: Gaussian width 1.44 rs and structure-factor amplitude rule — scaling audit

Research only. No HEG sampling; exact quadratic mode model with ideal/RPA S(q).
Library searched first (text equivalent; cloned `library/lib.py` not run —
execution-risk flag on cloned content): equal-variance-smoothing-width,
gaussian-density-field, effective-time-density-scaling,
one-coefficient-gaussian-charge. FAILED/OVERTAKEN/log: F-051 (box-unit
transfer fails at larger N), V-038 (a=(1-1/S)p, 26/50 only, 94% of joint
gain), V-039 (Gaussian layer, alpha=1.1156 tuned at 26/50).

## Derivation

Gaussian field U_b (fractional coords): 1/e width L/(2 pi sqrt(b)),
L = rs sqrt(pi N), so width/rs = sqrt(N/(4 pi b)). At N=26, b=1 this is
1.438 — the quoted 1.44 is sqrt(26/4pi), not a universal constant.
Keeping width = 1.438 rs at any N requires **b = N/26** (exactly the
transferred layer's factor). With b=1 fixed, width/rs grows to 2.43 at
N=74 and 3.01 at N=114.

Characteristic mode: displacement profile t exp(-t), t=|q_int|^2/(4b),
peaks at t=1, scaled q_char = k rs = 4 sqrt(pi b/N). With b=N/26,
q_char = 1.390 independent of N and rs. With b=1, q_char falls as 1/sqrt(N).

Amplitude rule a=(1-1/S)p with RPA 1/S = v = sqrt(S0^-2 + 8 rs/q^3),
S0 = ideal 2D structure factor. At q_char: 1-1/S = -4.70, -8.59, -11.31,
-16.33 at rs = 10, 30, 50, 100. The rule coefficient is strongly
rs-dependent; since a=-2 alpha exp(-t) and p=(t/4) exp(-t), it predicts
alpha ~ (v-1)/8 at t=1, i.e. alpha proportional to sqrt(rs) asymptotically
(v ~ sqrt(8 rs/q^3)), matching the effective-time sqrt(rs) scaling.

## Model test (o14.py, results.json)

Per-mode alpha*_m = (v_m-1) t_m/8 from the rule; alpha_opt = weighted mean
over integer shells (weights exp(-2t) q^2, and flat as sensitivity).
Cells N=26..114, rs=10..100.

- b=N/26: alpha_opt ratio vs 26/50 is N-independent to 0.2% (q^2 weight;
  6% flat) and follows sqrt(rs/50) to within 8% (rs10 ratio 0.414 vs
  0.447). Quadratic-model gain capture of alpha_pred = alpha(26,50)
  sqrt(rs/50) is >=99.3% everywhere.
- b=1: alpha_opt at rs50 grows 1.47x (N=42) to 3.20x (N=114) vs 26/50;
  constant alpha captures only 90% down to 53% of model gain. This is the
  same failure F-051 measured in states, here isolated to the amplitude
  coefficient.

## Prediction for a paired run (falsifiable)

On a reference state without the Gaussian layer, at N=58 or 74, rs=30:
b=N/26, alpha = 1.116 sqrt(30/50) = 0.864 should capture >=90% of the
gain of alpha refit at that cell; b=1, alpha=1.116 should capture
materially less (model: alpha_opt 1.9-2.3x larger, capture 68-78% at rs50).
Kill: refit alpha at 74/30 outside [0.65, 1.1], or b=1 matching b=N/26.

Caveat: model S is RPA/ideal, reference-state S differs (V-038 used measured
S); absolute alpha_char=1.41 at rs50 vs tuned 1.116, so only ratios are
predicted, normalized at 26/50.
