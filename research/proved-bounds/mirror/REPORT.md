# Mirror conditions (reflection positivity) in the sums-of-squares floors, J2 <= J1/2

H = J1 sum S_a.S_b over edges + J2 sum S_a.S_b over diagonals of the L x L torus, L even, L >= 4, J1 > 0, 0 <= J2 <= J1/2.
The floors of `../squares` use that <O'O> >= 0 and <O' (H - E0) O> >= 0. In this range of couplings the ground state has one more
property that those conditions do not contain: it is positive under reflection in a line between two columns.

## Statement

Let R be the columns 0 .. L/2 - 1 and a' the mirror image of a site a, (x, y)' = (-1 - x, y). Let theta be the map of operators on R to operators
on the other half that is antilinear, keeps products and sends S_a to -S_a'. For the uniform mixture over the ground states of H, and for all
operators F on R,

    <theta(F) F> >= 0.

Hence for operators O_1 .. O_n on R the matrix M_ij = <theta(O_i) O_j> is positive.

## Proof (after Dyson, Lieb and Simon 1978)

1. **Cut.** H = H_R + H_L + H_cut. H_L is the mirror image of H_R. The torus is cut in two places (between columns -1 and 0, and between
   L/2 - 1 and L/2), and the mirror maps each cut to itself. At each cut the bonds are sum_yy' K_yy' S_(y)' . S_(y'), where S_(y') sits on the border column of R
   and S_(y)' faces S_(y). K = J1 + J2 (shift + shift back) along the column. For L >= 4 every bond is counted once. The eigenvalues of K are
   J1 + 2 J2 cos q >= J1 - 2 J2 >= 0. K is real and symmetric, so it has real eigenvectors.
2. **Turn one half.** U turns all spins of the left half by 180 degrees about the y axis: S^x and S^z change sign, S^y does not. H_L does not change. A bond of the
   cut becomes -(X X' + Z Z' + (iY)(iY')) / 4 with X, Z and iY real matrices. So U H U' = h x 1 + 1 x h - sum_c k_c B_c x B_c with k_c >= 0 and real matrices h, B_c
   (left half x right half, identified by the mirror).
3. **Trotter.** exp(-b U H U') is the limit of products of (exp(-b h/n) x exp(-b h/n)) prod_c (1 + (b/n) k_c B_c x B_c). Multiplied out this is a sum with weights >= 0
   of terms X x X with X real. For any matrix F, tr[(F* x F)(X x X)] = tr(F* X) tr(F X) = |tr(F X)|^2 >= 0 (F* is the complex conjugate). So tr[(F* x F) exp(-b U H U')] >= 0.
4. **Turn back.** U' (F* x 1) U = theta(F): the complex conjugate changes the sign of S^y, the turn changes the sign of S^x and S^z.
   So <theta(F) F> >= 0 in every thermal state.
5. **Temperature to zero.** The thermal state tends to the projector on the ground states divided by its trace. This is the state of `../squares`: it has every symmetry
   of the lattice, spin rotations and time reversal, whether the ground state is unique or not. By the lattice symmetries one position of the mirror is enough.

## Blocks

For an operator O of n spins, written as (phase) times products of Pauli matrices on different sites, theta(O) = (-1)^n (O with every site replaced by its image)^+. So
M_ij = (-1)^n <(O_i')^+ O_j> is a Gram entry of `../squares` with a sign: **no new moment appears**, only more positive matrices. `mirror.py` takes, from each Gram block, all operators and
all shifts that fit into R, separately for odd and even numbers of spins (entries between the two vanish by time reversal), in momentum along the cut, and splits
them by the mirror inside R (x -> L/2 - 1 - x), which commutes with theta. At spin 0 the operator 1 is included.

The same argument at two different times gives <theta(F) (H - E0) F> >= 0 (the kernel <theta(F)(s) F(t)> is positive in s and t; look at its Fourier transform at large
frequency), so the ground-state block has mirror blocks too.

## Result: true, and broken by the solver's moments, but worth very little

| cell, operators | J2 | without mirror blocks | with mirror blocks | exact | share of the gap |
|---|---|---|---|---|---|
| 4 x 4, small set | 0.5 | -0.534229 / -0.534099 | -0.534217 / -0.534093 | -0.528620 | none visible |
| 4 x 4, small set | 0 | -0.704662 / -0.703758 | -0.704719 / -0.703761 | -0.701780 | none visible |
| 6 x 6, full (stronger) set | 0.5 | -0.509474 / -0.509090 | -0.509313 / -0.508886 | -0.503810 | about 3% (+0.00016 to +0.00020) |

The two numbers are the solver's values from the moments and from the certificate; they meet at convergence, and the limit is expected between them. At 6 x 6 both columns had the same number of steps
(1000 common ones, then 550 with and 550 without mirror blocks). These are solver values, not proved floors.

How far the moments of the 6 x 6 solution without mirror blocks break the condition (weighted sum of negative eigenvalues; operators are scaled to mean square 1 in the fully mixed state):

| block | operators | least eigenvalue | negative eigenvalues | their sum |
|---|---|---|---|---|
| spin 1, one and three spins | 111 | -0.56 | 105 | -1.5 |
| spin 1, two and four spins | 183 | -0.90 | 254 | -8.9 |
| spin 0, no, two and four spins | 34 | -1.00 | 42 | -2.5 |
| spin 0, chiralities | 8 | -0.08 | 7 | -0.07 |
| spin 2, pairs | 27 | -0.26 | 27 | -0.5 |
| ground-state block, pairs | 27 | -0.10 | 1 | -0.02 |
| ground-state block, chiralities | 8 | +0.26 | 0 | 0 |

So the condition is new information, but the energy hardly depends on it: other moments with nearly the same energy satisfy it. A likely reason: replacing the correlations
between the two halves by their "positive part" keeps the Gram matrices positive and can only lower the energy (this is how Dyson, Lieb and Simon show that the ground state has
this property), so the cheapest solution tends to have the property where it matters.

The cost is large: at 8 x 8 (178 + 322 + 12 + 74 + 64 + 12 + 64 operators in the new blocks) a step takes about five times as long (1.7 s against 0.35 s).

8 x 8, full (stronger) set, J2 = 0.5 (`logs/8x8_wide_1-2.log`), started from the stored certificate without mirror blocks: after 670 steps with them the solver values are
-0.507947 (moments, still moving) and -0.506265 (certificate; -0.506131 ninety steps earlier). The run without them ended at -0.506723 and -0.506271. So **no gain is visible at 8 x 8; the run had not
converged**, and there is no proved floor with mirror blocks to set against -0.506565388. Blocks that carry weight in that certificate (trace of Z after 580 steps; Gram blocks together 0.55): spin 1 with one
and three spins 0.019, with two and four 0.023, spin 0 even 0.009, spin 2 0.006, chiralities 0.0001, ground-state mirror blocks 0. Gains per block type were not separated by runs.

## What else was tried

- **Infrared bound** (Dyson, Lieb, Simon; Kennedy, Lieb, Shastry), J2 = 0. For S_q = N^(-1/2) sum e^(iqx) S^a_x it says <S_-q (H - E0)^-1 S_q> <= 1 / (4 E(q + Q)), E(q) = 2 - cos q_x - cos q_y,
  Q = (pi, pi), hence S(q)^2 <= <S_-q (H - E0) S_q> / (4 E(q + Q)). On the exact 4 x 4 ground state S(q) is 0.65 to 0.69 of this bound at every q (`trials/infrared.py`), so the bound on the
  susceptibility is loose by more than a factor of two. The solver's S(q) would have to be 45% too large before the condition acts: not built.
- **Signs of moments from the Marshall rule** at J2 = 0: not tested.
- J2 = 0 with the full set, and 10 x 10: not run.

## Checks

- `python3 check_exact.py 1/2 small` and `... 0 small` (20 s each): against the exact 4 x 4 ground state all mirror blocks are positive (least eigenvalue above -2e-16), 420 random entries agree with
  state vectors to 1e-13 (theta applied by hand), energy and Gram blocks as before, the maps are adjoint and the normal matrix agrees. The control behaves as it must: at J2 = 3/5 the spin-1 blocks have
  eigenvalues down to -0.57, at J2 = 1 down to -5.
- `proof.py` handles the new blocks (it refuses them for J2 > J1/2). One short 4 x 4 run through it: proved -0.54093 at J2 = 1/2, exact -0.52862.
- Not checked: the full operator set on 4 x 4 (the comparison takes about an hour), 4 x 6, any stored certificate with mirror blocks (none is kept).

## Files

`mirror.py` the new blocks; `relax.py`, `solve.py`, `proof.py`, `certify.py`, `reduce.py`, `words.cpp`, `positive.cpp` the stronger square code with these blocks added; `trials/` the runs of the tables above;
`logs/` their output.
