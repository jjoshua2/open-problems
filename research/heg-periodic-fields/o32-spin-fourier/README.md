# O-32: spin Fourier block on the optimized undamped 54/90 state

Research only, own sampling / reweighting. No PR.

## Question

F-113: spin Fourier modes added to the charge-mode amplitude block gave a
held-out increment of +0.10 ± 0.10 µHa/e at BCC54/rs90 on the damped
candidate, with the note to test again on the optimized undamped state
(backlog O-32).

## State and bank

Exact-singlet pencil + spin-independent backflow + pair/three-density
correlations, direct sampling, pinned E = -8462.131 ± 0.172 µHa/e,
translation-projected -8467.411 ± 0.169 µHa/e (own sampling, 20 chains).
This test uses every third config of that bank (6,000 configs, rows 0-26
up), base pinned subset mean -8462.024 ± 0.207 (chain SE). The bank and
state code are not on this branch (local `qmbl-pencil-iter2/`); the scripts
here read them by path.

## Forms tested, per reciprocal shell s = |n|^2

- Sz form (diagonal amplitude, contaminates total spin):
  exp(sum_s c_s F_s), F_s = (1/(N n_q)) sum_q |sum_i (s_i/2) e^{i q.x_i}|^2.
  Exact paired reweighting: E_L(c) is quadratic in c with analytic
  grad/lap of F_s (FD-checked). Damped-SR direction + step scale, both
  chosen on an inner split; held-out chains scored.
- Invariant form (operator, preserves S=0 exactly):
  exp(sum_s c_s A_s), A_s = (1/(N n_q)) sum_q |S(q)|^2.
  Only exact linear response is computed: dE/dc_s = 2 Cov(a_s, E_L) with
  a_s = (A_s Psi)/Psi from spin-flip determinant ratios (rank-2 row
  updates per quadrature node; checked against direct mask-flipped
  determinants to 1e-10). No exact E(c) for this operator form.

Primary shells s <= 18 (q <= 4.38, cf. F-113 cutoff 4.5); extended
s <= 27 (q <= 5.36, cf. 5.6).

## Result: no resolved gain

Held-out paired gain E(c) - E(0), µHa/e, pooled over both cross-fit folds:

| form | primary s<=18 | extended s<=27 |
|---|---|---|
| Sz, exact reweight | -0.128 ± 0.102 (ESS 0.98) | -0.037 ± 0.072 (ESS 0.99) |

Per-shell gradients dE/dc_s are all within ~1 SE of zero for both forms
(largest |gradient| 0.17 ± 0.23 µHa/e per unit c; see results.json).
The invariant and Sz gradients agree shell by shell, as expected since
a_s and F_s are 0.96-correlated on this bank.

## Negative kept: SR quadratic model badly overpredicts here

The SR-quadratic model (Hessian = 2 Cov(F)) predicts held-out gains of
-2.2 ± 0.6 µHa/e for the invariant direction, but the exact Sz line scan
along the same direction turns positive by step scale 0.5 and reaches
+5 µHa/e at scale 1: exact curvature is far larger than 2 Cov(F) because
F depends on the coordinates and the kinetic derivative terms dominate.
Do not quote SR-quadratic gains for coordinate-dependent amplitude
features without an exact line scan. (An unconstrained reweighted fit is
also spurious: ESS collapses and the finite-sample estimate is unbounded
below.)

## Conclusion

O-32 closed as no resolved gain: on the optimized undamped state the spin
Fourier block is worth at most ~0.1-0.2 µHa/e, consistent with F-113.
Worth retrying only with an exact E(c) evaluator for the invariant
operator form, which the linear response gives no reason to expect to
differ materially from the Sz result.

## Repeat

```
cd ~/workspace/qmbl-pencil-iter2   # bank + state code
OPENBLAS_NUM_THREADS=1 python3 o32_spin_fourier.py   # ~3.5 min, writes bank_features.npz
python3 analyze_o32.py
```
