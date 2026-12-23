# O-13: crossover vs 4/3 interaction law at high density (research only)

Library first: `find crossover interaction` -> formulas/motion-amplitude-interaction-law.md
(also saturating-spin-response, kinetic estimator, --to Hubbard checked; lib.py itself
not run, cloned-code execution-risk flag, find replicated in own code).

## Derivation
x = 10/rs. Power: I = 150 x^(4/3). Crossover: I = 253.198 x^(3/2)/(1+0.694804 sqrt(x)) uHa/e.
Local exponent alpha = d log I/d log x: power 4/3 exactly;
crossover alpha = 3/2 - (1/2) u/(1+u), u = 0.694804 sqrt(x).
alpha = 4/3 at u = 1/2, i.e. rs = 19.31. alpha -> 3/2 as rs -> infinity, -> 1 as rs -> 0.

## Separation (power above crossover)
rs 0.5: 47.7%, 1: 29.0%, 2: 15.7%, 3: 10.0%, 5: 4.6%, 8: 1.4%, 10: 0.4%.
3-sigma decision needs SE <= 5.2% at rs2, <= 3.3% at rs3, <= 1.6% at rs5.
Archived 42/rs1 pooled SE was 4.4%, so rs2 is decidable at existing precision; rs5 is not.

## Archived scoring
42/rs1 pooled 2593 +- 115: power z = +5.57 (rejected), crossover z = -0.77.
rs8 local slope 1.142 +- 0.096: power z = 1.99, crossover alpha 1.281 z = 1.45.
Neither law fits the slope well; crossover is closer but not confirmed by it.

## Locked predictions (42e, same trial family, before any new sampling)
- rs2: crossover 1108.6, band [1019.9, 1197.2]; power 1282.5. Kill crossover outside [975.5, 1241.6].
- rs3: crossover 679.3, band [624.9, 733.6]; power 746.9. Kill outside [597.7, 760.8].
- rs5: crossover 361.2, band [332.3, 390.1]; power 378.0 (inside band: rs5 cannot decide).
Band = +-8% (library page: family misses under 6% at rs>=8). Evidence: research only,
no new sampling. Repeat: python3 crossover.py
