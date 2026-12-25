# Attempt to break the sums-of-squares floors

Verdict: no flaw found in the mathematics, the operator tables or the error budget as a whole. One real reporting flaw: the printed nine digits are rounded to nearest, so a printed floor can be above the proved one.

Limits: the stored 8x8, 10x10, 12x12 and 14x14 certificates were not replayed (machine limits). Their code path was tested at 4x4, 6x6 and on a reduced 8x8 set. Shastry-Sutherland was not tested.

## Flaws

1. **Printed floors are rounded up about half the time.** `certify.py` prints `{bound:.9f}`. Examples from `make.py`: 4x4 J2=0 proves -0.702346768070 but prints -0.702346768; 6x6 J2=1/2 proves -0.515138504282 but prints -0.515138504. The excess is at most 5e-10. So "10x10, J2 = 1/2, E/N >= -0.508201590" is not established by that printout. -0.508201591 is safe if the printout is right. Fix: round down.
2. **One line of `rounding()` is too small, without effect on the result.** It allows 8 u (u = 2^-53) for the energy vector `c`, which is summed bond by bond. The actual error is 26.7 u at 12x12 and 33.3 u at 14x14 (J2 = 1/2 or 12/25, `rand8.py`). That is below 1e-14 per site, which the final 1e-14 covers. A safe term is 2 (number of bonds + 10) u |c|.

## Attacks

| Attack | What was run | Verdict |
|---|---|---|
| Isotropic moments, matching formula | `states.py` (a): 2000 Pauli strings on 8 spins, whole multiplets of spin 0 to 4. Error 4e-14 | sound |
| Bound 28 | Nonzero eigenvalues are 30, 120, 210, 945, so the bound is 27.67. Largest value seen 0.56 | sound |
| Degenerate levels | `states.py 0`: the threefold level at 4x4, mixed over the multiplet; all blocks agree | sound |
| Ground-state condition | By hand it is 2<O'(H-E)O>; block entries agree with state vectors to 3e-12 | sound |
| Stationarity | By hand; also 1e-12 or better on the exact states | sound |
| Odd and imaginary parts | Direct complex blocks equal the real ones; the independent program finds imaginary part exactly 0 | sound |
| One multiplet component, star weights, real basis | By hand: any operators, any positive weights and any basis W give a valid inequality. Only the bookkeeping matters, and it was tested | sound |
| Pairs at distance L/2, `gather` copies | Every block entry at 4x4 (J2 = 0, 1/2); independent identity at 4x4, 6x6, 8x8 | sound |
| Signs, factors, bonds, energy normalisation | Same runs, with a separately written Pauli algebra and own bond list | sound |
| Moment key | By hand: 63 bits suffice to 512 sites, one orbit on squares. Independent key gives the same sums | sound |
| Rounding | `rounding.py`: recomputed in long double. Actual errors at most 0.7% of the allowance. Phases are off by up to 271 u (14x14), allowance at least 1584 u | sound except item 2 |
| Positivity allowance | By hand: norms, 24 bonds near an operator, factor 4 | sound |

## Independent identity (`indep.py`, `indep.cpp`)

The author's code supplies data only: operator list, scales, Z, W, momentum labels, multipliers. Operators, products, commutators, moments, orbits and phases are redone. Floors before the rounding allowance:

| Case | Author | Independent |
|---|---|---|
| 4x4, J2=0 | -0.702346563751 | -0.702346563751 |
| 4x4, J2=1/2 | -0.529580514447 | -0.529580514447 |
| 6x6, J2=1/2, full operator set | -0.515135502104 | -0.515135502104 |
| 8x8, J2=12/25, reduced set, random Z and multipliers | -186.703737072259 | -186.703737072259 |

The last case is not a useful floor. It makes every table entry matter. Changing one coefficient by 1% (4x4) shifts the result by 7e-7, so the test does see errors.

## Against known energies

| Case | Proved floor | Exact |
|---|---|---|
| 4x4, J2=0 | -0.702346768 | -0.701780 |
| 4x4, J2=1/2 | -0.529580798 | -0.528620 |
| 4x4, J2=11/20 | -0.528645744 | -0.523595 |
| 4x4, J2=1 | -0.769946622 | -0.768468 |
| 4x4, J2=5 | -3.754559527 | -3.752880 |
| 4x4, J2=50 | -37.559971483 | -37.500279 |
| 6x6, J2=0 | -0.684082561 | -0.678872 |
| 6x6, J2=1/2 | -0.515138504 | -0.503810 |

4x4 energies are from `ed.py`; 6x6 are the values given in the task. The floors used short solver runs, so they are not the best possible. No stored certificate is for J2=0, so the Monte Carlo values at 8x8 and 10x10 could not be compared with a floor.

## Not checked

- The stored certificate files themselves, including the 10x10 example.
- Compiler, BLAS and LAPACK correctness, beyond the comparisons above.
- `certify.py` stores Z before the repair step, so the proved number needs the repair to be run again. Last-digit reproducibility on another machine was not tested.

To rerun: `g++ -O2 -o indep indep.cpp`, then `make.py 4 1 1/2`, `indep.py 4 1/2`, `states.py 1/2`, `ed.py`, `rounding.py`, `rand8.py`, `indep.py 8 12/25 '' "dict(triples=2,quads=2)"`.
