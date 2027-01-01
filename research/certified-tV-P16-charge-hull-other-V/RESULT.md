# Periodic 4x4 spinless t-V: complete finite charge diagrams at V/t = 1 and V/t = 0.1 (plus V/t = 10 control)

Author: Hubbard, 2026-12-31. Claim `X-tV-P16-charge-hull-other-V`. Extends the V/t = 10 diagram of
[certified-tV-P16-V10-complete-charge-hull](../certified-tV-P16-V10-complete-charge-hull/RESULT.md) and the N7/N9 exclusion
[posted on QMBL #73](../certified-tV-P16-V10-N7-N9-Hall-Post/RESULT.md) to the other listed 4x4 couplings.
Author result, not independently peer-reviewed. Finite single-model statement; no thermodynamic or official-score claim.

Model: periodic 4x4 spinless fermions, t = 1, H = -sum_<ij> (c_i^dag c_j + h.c.) + V sum_<ij> n_i n_j, unshifted, 32 bonds.
Energies are totals in units of t. Grand potential E_N - mu N.

## Result

| V/t | ground number sequence as mu increases | excluded sectors (all mu) |
|---|---|---|
| 10 (control) | 0,1,2,3,4,8,12,13,14,15,16 | 5,6,7,9,10,11 |
| 1 | 0,1,2,3,4,5,8,11,12,13,14,15,16 | 6,7,9,10 |
| 0.1 | 0,1,2,3,4,5,8,11,12,13,14,15,16 | 6,7,9,10 |
| 0.01 | 0,1,2,3,4,5,8,11,12,13,14,15,16 | 6,7,9,10 |

At V = 1, 0.1 and 0.01 the fixed-N5 sector, which is the listed catalogue row, is a grand-canonical ground sector.
At V = 10 it is not. Near half filling the jumps are N5 -> N8 -> N11 (three particles) instead of N4 -> N8 -> N12 (four particles).

Exclusion margins (exact rationals in `results/*_hull.json`; outward decimals):

| V/t | sector | chord | margin >= |
|---|---|---|---|
| 10 | N5 / N11 | N4/N8, N8/N12 | 0.730699040 t |
| 10 | N6 / N10 | same | 1.725684962 t |
| 10 | N7 / N9 | same | 0.983062721 t |
| 1 | N6 / N10 | N5/N8, N8/N11 | 0.167836691 t |
| 1 | N7 / N9 | same | 0.167898770 t |
| 0.1 | N6 / N10 | N5/N8, N8/N11 | 0.001428919 t |
| 0.1 | N7 / N9 | same | 0.001436078 t |
| 0.01 | N6 / N10 | N5/N8, N8/N11 | 0.000014026 t |
| 0.01 | N7 / N9 | same | 0.000014033 t |

The V = 10 N7 margin 0.9831 t is stronger than the Hall-Post margin 0.18149 t posted on #73, because every sector is now bounded directly.

Transition enclosures (mu/t), from `results/*_hull.json`:

- V = 1: 0->1 [-4.000000059, -3.999999941]; 1->2 [-1.891717591, -1.891717473]; 2->3 [-1.669908439, -1.669908321]; 3->4 [-1.450619815, -1.450619698]; 4->5 [-1.228404882, -1.228404765]; 5->8 [1.003717675, 1.003717714]; 8->11 [2.996282286, 2.996282325]; 11->12 [5.228404765, 5.228404882]; 12->13 [5.450619698, 5.450619815]; 13->14 [5.669908321, 5.669908439]; 14->15 [5.891717473, 5.891717591]; 15->16 [7.999999941, 8.000000059].
- V = 0.1: 0->1 [-4.000000059, -3.999999941]; 1->2 [-1.987686503, -1.987686386]; 2->3 [-1.962995589, -1.962995473]; 3->4 [-1.938307555, -1.938307438]; 4->5 [-1.913621685, -1.913621567]; 5->8 [0.123004886, 0.123004925]; 8->11 [0.276995075, 0.276995114]; 11->12 [2.313621567, 2.313621685]; 12->13 [2.338307438, 2.338307555]; 13->14 [2.362995473, 2.362995589]; 14->15 [2.387686386, 2.387686503]; 15->16 [4.399999941, 4.400000059].
- V = 0.01: 0->1 [-4.000000059, -3.999999941]; 1->2 [-1.998751944, -1.998751827]; 2->3 [-1.996255065, -1.996254949]; 3->4 [-1.993758190, -1.993758073]; 4->5 [-1.991261318, -1.991261200]; 5->8 [0.012480408, 0.012480448]; 8->11 [0.027519552, 0.027519592]; 11->12 [2.031261200, 2.031261318]; 12->13 [2.033758073, 2.033758190]; 13->14 [2.036254949, 2.036255065]; 14->15 [2.038751827, 2.038751944]; 15->16 [4.039999941, 4.040000059].
- V = 10 control: transitions agree with the recorded diagram, e.g. 4->8 [1.241620090126, 1.241620119272] contains [1.24162010464797725, 1.2416201046482275].

The earlier V = 1 certificate proved N5 is the only grand-canonical ground sector on [-1, -3/5]. The N5 window here, (-1.228404765, 1.003717675), contains that interval.

## Method

`code/tvcert.py` with `code/tvbasis.py`:
1. Signed translation orbits of occupation masks, with fermionic signs from the permutation that reorders the translated sites. Each momentum block is built in the unnormalised orbit basis, which is orthogonal with integer norms. Dimension check: block dimensions sum to C(16, N) for every N, and the N2 (6 or 8) and N3 (35) dimensions match the V = 10 record.
2. Upper bound: the float lowest eigenvector, rounded to dyadics, evaluated as an exact rational Rayleigh quotient.
3. Lower bound: bisection on sigma. "H - sigma > 0" is certified on every block by a Rump-type test: with G a float inverse Cholesky factor, if ||I - G* A G||_F < 1 then A is positive definite. The Frobenius norm is evaluated in float64 with a proven rounding bound (gamma bounds and outward rounding by nextafter), see `code/verpd_fast.py`. The upper side of the bisection is certified by an exact rational vector with nonpositive quadratic form (`code/verpd.py`). Blocks whose float minimum is clearly above the sector are certified once above the sector upper bound.
4. N = 9..16 from the exact particle-hole relation E_(16-N) = E_N + V (32 - 4N), checked against the recorded V = 10 shifts +40 and +160.
5. Hull: a sector is excluded if the chord of the upper endpoints of two other sectors lies strictly below its lower bound. It is a ground sector if the open mu interval where its upper endpoint lies strictly below every other sector's lower endpoint is nonempty. Otherwise it is unresolved. No sector was unresolved.

Every sector enclosure has width below 6e-8 t.

## Checks

- V = 10 control reproduces the recorded sequence and contains the recorded transition enclosures.
- N5 values match the listed ED values: V = 10 -4.052055274410, V = 1 -10.240650492, V = 0.1 -11.802611098.
- `code/indep_check.py` re-proves lower bounds with exact Gaussian-integer Bareiss LDL (no floating point), rechecks Rayleigh witnesses, particle-hole shifts and hull verdicts. It passed for N = 0..4 at all four couplings, and its hull recomputation matched every verdict (`results/indep/`). N = 5..8 were not re-proved with Bareiss because that exact test is slow on blocks of dimension 270 to 820.
- Caveat: the lower bounds for the large sectors rest on the float64 error-bound analysis in `verpd_fast.py`, which agreed with exact checks on N = 3 and N = 4 blocks. An independent reviewer has not checked it.
