# O-28: g0(N), beta(N) cannot be derived from ideal S0 / exchange

Research only. No new sampling. Library lookup first
(`python3 library/lib.py find saturating spin response`, `--to Hubbard`):
saturating-spin-response, spin-polarization-response,
interaction-spin-independence, rpa-charge-jastrow-2d. Prior failures
F-094 (zeta^4 transfer), F-076/F-077 (spin pricing), E-088 (saturating
check inconclusive) are different tests; this derives the shape.

## Question

dA(zeta) = A(zeta) - A(0) at rs=22, g = dA/zeta^2. N=50 fit
g = 81.1/(1+1.5 zeta^2) (beta = +1.5, saturation); N=26 g instead grows
(11.0 at zeta=.615, 24.5 at .923). Derive g0(N), beta(N) from ideal
structure factor / exchange.

## Result: every ideal shape has beta <= 0

`spin_response_shapes.py` (numpy, <1 s) fits one overall scale K per N,
no shape parameters, to the archived A values (SPIN.md c3c097e;
spin-zeta4, spin-g-saturating results):

| shape | beta_eff | N=26 chi2 (dof1) | N=50 chi2 (dof2) |
|---|---:|---:|---:|
| zeta^2 (same-spin pairs) | 0 | 1.50 | 0.82 |
| exchange [(1+z)^1.5+(1-z)^1.5]/2-1 | -0.08 | 1.29 | 0.95 |
| ideal-T continuum (8-shell RPA mismatch) | -0.64 | 0.53 | 2.49 |
| ideal-T exact finite occupation | -1.12 | 1.11 | 6.24 |
| saturating beta=+1.5 (control, fitted at N=50) | +1.5 | 4.05 | 0.00 |

Why beta <= 0 is forced at this level:

- Same-spin pair fraction change is exactly zeta^2.
- 2D exchange shape expands (3/8)zeta^2[1+zeta^2/16+...]: g grows.
- Ideal charge structure factor at small q (q = k r_s):
  S0(q,zeta) = (sqrt2 q/pi)[1 - zeta^2/8 - 5 zeta^4/128 - ...],
  from S0 = (q/(pi sqrt2))[sqrt(1+zeta)+sqrt(1-zeta)] + O(q^3).
  S0 falls with zeta, so the RPA coefficient
  T_q = .5[1/S0 - sqrt(1/S0^2 + 8 r_s/q^3)] rises convexly;
  the eight-shell mismatch sum has g(.80)/g(.48) = 1.45 (continuum)
  or 2.63 (exact occupation), i.e. beta_eff = -0.64 / -1.12.
  The minority exchange hole shallowing does not saturate the charge
  response in the ideal gas; it steepens it.

Measured beta from the two largest-zeta points (MC error propagation,
shared A(0) kept): N=26 beta = -0.81 [-1.14,-0.35] (16/84%), consistent
in sign with ideal shapes; N=50 beta = +1.45 [-0.01,+4.66], so
beta <= 0 is only ~1 sigma away. The N=50 saturation is not resolved
against the derived shapes: exchange chi2 = 0.95 on 2 dof.

g0(N) is also not an S0 quantity: the ideal-T shell sum is similar at
both sizes, yet fitted scales differ, K_idealT = 5.71 (N=26) vs 10.06
(N=50), K_zeta2 = 21.7 vs 44.1. The checkpoints/families differ
(N=26 source balanced at rs=30; A(0) = -24.52 vs -35.01), so g0
confounds N with checkpoint. Exact finite-occupation S0 is worse than
continuum at 29+21 (predicted dA -3.53 vs measured +1.77+-4.94):
shell-1 S0 jumps 0.20 -> 0.24 on changing occupation, which the
interacting state does not follow.

## Decisive rerun spec (not run here)

Repeat 25+25, 37+13, 45+5 at rs=22, same checkpoint, to per-ensemble
SE(A) <= 1 microHa/e (~12x the archived 80 rows, i.e. ~1000
rows/ensemble at 24 chains; SE(A) <= 2 already gives ~3 sigma).
Then SE[g(.48)-g(.80)] = 5.4 (at SE(A)=1), separating measured
+18.9 from ideal-T -13.8 and from saturation. Fresh-cell alternative:
49+1 (zeta=.96, closed shell), dA anchored at 45+5: saturating 31.4,
zeta^2 38.2, exchange 39.5, ideal-T 48.6-53.0 (the last implies
A(49+1) > +13, implausible against A(25+1) = -3.63 at N=26, so
linear ideal-T extrapolation is already strained). The 29+21 point
cannot decide this: all shapes predict dA = 0.7-2.0 there.

## Library

Formula page added on research-index:
library/formulas/ideal-spin-response-shape.md
