# Floors for the Bose-Hubbard cells from sums of squares

Model: H = - sum_<ij> (b_i' b_j + h.c.) + (U/2) sum n_i (n_i - 1) on periodic L x L squares with exactly N = L^2 bosons.
For any operator O the ground state has <O' O> >= 0. A positive combination of such statements that adds up to H - e
proves E/N >= e. We search the combination with a semidefinite solver and prove the result separately.

## Results

| Cell (registry: BoseHubbard/...) | L | U | Old floor | New floor | Best energy | Old gap | New gap |
|---|---|---|---|---|---|---|---|
| square_64_P_b64_U16.8 | 8 | 16.8 | -0.851 | **-0.559217** | -0.54783 | 55.3% | 2.1% |
| square_64_P_b64_U17 | 8 | 17 | -0.841 | **-0.548319** | -0.53804 | 56.3% | 1.9% |
| square_64_P_b64_U8.5 | 8 | 8.5 | -1.75 | **-1.562108** | -1.544668 | 13.3% | 1.1% |
| square_100_P_b100_U16 | 10 | 16 | -0.902 | **-0.607178** | -0.58972 | 53.0% | 3.0% |
| square_100_P_b100_U20 | 10 | 20 | -0.698 | **-0.435383** | -0.43329 | 61.1% | 0.5% |
| square_144_P_b144_U16.8 | 12 | 16.8 | -0.851 | **-0.557237** | -0.5432 | 56.7% | 2.6% |
| square_256_P_b256_U16.8 | 16 | 16.8 | -0.851 | **-0.566026** | -0.54191 | 57.0% | 4.5% |
| square_400_P_b400_U16.8 | 20 | 16.8 | -0.851 | **-0.563174** | -0.54182 | 57.1% | 3.9% |

Gap = (best energy - floor) / |best energy|. The best energies are the registry's; they are not proved by us.

## The proof

The cell is finite and N is fixed, so all sums are finite and no occupation is cut off anywhere.

1. **The state.** In the occupation basis H has only off-diagonal entries <= 0 and connects all configurations. So the
   ground state is unique, has positive amplitudes, and is invariant under translations and the point group. All means
   are real, <X> = <X'>, and <n> = 1 on every site.
2. **Operators on a site.** For occupations a, b <= M = 3 we use E_ab = |a><b|. Everything above is handled exactly by
   Q = 1(n > M), R = n Q and B = b Q. Then
   - b = sum_{m=1..M} sqrt(m) E_(m-1,m) + B, with nothing left out;
   - B'B = R, BB' = (M+1) E_MM + R + Q, E_ab Q = 0, and B E_ab = 0;
   - 1 = sum_a E_aa + Q, which removes E_11 and leaves independent moments.

   A product that leaves this list (for example E_MM B) is not tracked: its Gram entry stays free, and the certificate is zero there.
3. **The tail is paid by the interaction.** n(n-1) >= M n for n > M. So U n(n-1)/2 >= U sum_{m<=M} m(m-1)/2 E_mm + (U M/2) R,
   with equality for n <= M + 1. Using the right side can only lower the energy. Apart from Q <= R/(M+1) in step 9, no other
   inequality is used for high occupations.
4. **Size of the moments.** Every moment is a mean of a product of the letters above. Its matrix elements are >= 0, so the mean is >= 0 (step 1).
   It is also at most 1: products of E_ab and Q have norm 1; <X R> <= <R> <= <n> = 1; and
   <X B_i> <= <R>^(1/2), <X B_i' B_j> <= <R_i>^(1/2) <R_j>^(1/2). The checker confirms that no other combination of R and B occurs.
5. **Gram blocks.** For operators O_i and their translates, sum_r e^(ikr) <O_i' T_r O_j> is a positive matrix for every momentum k
   of the cell. Blocks: charge -1, charge +1, charge 0 with the constant operator, charge -2, charge +2.
6. **Positive entries.** Gram entries that contain E_11 are sums of several moments. They are means of products of letters too, so they are >= 0 as well.
   The search scales these rows by 0.3 times the root of the size of their orbit; the files store the multipliers (`tau`) for the rows without this factor.
7. **Equalities.** <n> = 1, and <[H, X]> = 0 for X = E_21(i) E_01(j) on neighbours, with the exact H. (The multiplier of the second one is about 0 in all stored certificates: it does not matter.)
8. **The floor.** Given positive Z(k), multipliers for the equalities and nonnegative multipliers for step 6, the energy per site is
   sum_k tr(Z G)/N + equalities + step 6 + a combination of moments. Its constant term is the floor. A positive left-over coefficient
   costs nothing (step 4). A negative one is paid as follows.
9. **Paying small negative terms.** A product X of matrix units with rows a_i and columns b_i has <X> <= (<prod E_aa> + <prod E_bb>)/2, and a
   product of projectors is at most each of its factors. Also Q <= R/(M+1), and <n> = 1 gives <E_00> = <E_22> + 2<E_33> + <R> - <Q>.
   So nearly every moment is at most a combination of <E_22>, <E_33> and <R>. The search for L >= 10 runs at U - s with
   s = 0.004 to 0.012, which leaves s (<E_22> + 3<E_33> + 1.5<R>) of interaction energy to spare. The small negative terms are charged to it.
   What is not covered costs its full size.

`proof.py` does steps 8 and 9 in double precision. Each Z(k) is compared with C C' from a Cholesky factor, which is positive whatever C is.
The difference, the error of evaluating Z(k), and the rounding error of every coefficient are bounded by counting operations.
The total allowance is about 3e-9 per site.

### Operators

Set `wide`, up to translations and the point group (E_12 means |1><2|; "near" is distance 1, sqrt 2 or 2):
- charge -1: E_01, E_12, E_23, B; E_01 or E_12 times E_00 or E_22 on a near site; E_02 or E_13 times E_10 or E_21 on a neighbour.
- charge +1: the adjoints.
- charge 0: 1, E_00, E_22, E_33, Q; E_10 or E_21 times E_01 or E_12 on a neighbour; two of E_00, E_22 on neighbours.
- charge -2 and +2: E_02, E_13; two of E_01, E_12 on neighbours; the adjoints.

Set `bond` (used for L = 20, five times cheaper): the same, but "near" is distance 1 only.

All relative positions on the torus are used, and moments that are equal on the torus are identified, so each certificate belongs to one cell.

Two cells are not at the limit of the method. L = 16: the search with `wide` ended near -0.5565, but it was too short for the certificate to match it.
L = 20: `bond` has converged (its limit is about -0.5627); `wide` should give about -0.557 there, but was stopped for lack of time.

## Files and replay

- `relax.py`: site algebra, moments, Gram blocks in momentum space. `operators.py`: operator sets.
- `solve.py`, `positive.cpp`: Douglas-Rachford iteration with Anderson acceleration (from `../squares`), polish and repair. Not trusted.
- `proof.py`: the checker. `certify.py`: search and replay. `certificates/`: one file per cell.
- `check_exact.py`: comparison with exact ground states without occupation cut-off.

```
python3 replay.py                  # proves every stored certificate again and compares with floors.csv
python3 check_exact.py             # exact comparison, about four minutes
python3 certify.py wide 8,16.8     # searches a new certificate (two minutes at L = 8, about eight at L = 16)
python3 certify.py bond 20,16.8    # the same with the smaller operator set
```

The stored certificates come from slightly different schedules: L = 8 from an earlier version of the script, L = 10, U = 16 from fewer steps
with s = 0.008, L = 16 from about half the present steps, which was too short. The checker does not depend on this.

## Checks

`check_exact.py`, all passed:
- 6 bosons on 4 x 4 sites (U = 2, 1, -1; every occupation up to 6, levels above M filled): each kind of Gram entry (a random member of each
  orbit), each commutator entry, the stationarity equalities, the energy with its tail inequality, and the bound 1 on every moment agree
  with the exact ground state to about 1e-13; all momentum blocks are positive.
- 9 bosons on 3 x 3 sites (one per site, 24310 states, nothing cut off): the bounds of step 9 hold for every moment; proved floors -0.676175, -2.652275 and -3.250325 against exact energies
  -0.674634, -2.647646 and -3.243841 at U = 16.8, 4 and 2. The certificate reproduces the energy with the exact moments to 1e-15.
- The tables of the real cells (L = 8, 10, 12, 16 with `wide`, L = 20 with `bond`), on uncorrelated states with different random amplitudes on every
  site and up to 6 bosons per site, averaged over all symmetries of the torus: all blocks are positive, energy and density agree to 1e-14.

## What did not help

- Three-site operators (two holes around a doublon and the reverse): 0.0001 or less per site at L = 8, U = 16.8.
- Ground-state conditions <O' [H, O]> >= 0 for neighbour pairs: no visible gain.
- One certificate for all larger cells (entries free beyond distance 3 to 5): 0.01 to 0.02 worse than using all distances.
  U = 16.8 sits almost exactly at the Mott transition (about 16.74), where correlations are long-ranged. So each cell has its own certificate.

What helped at L = 8, U = 16.8 (solver values): neighbour dressing only -0.5717; plus two-step, pair and charge 2 operators -0.5659;
dressing up to distance 2 and step 6 (positive entries) -0.5590. Dressing at still larger distances should gain more: on 3 x 3 sites,
where all other sites are dressed, the floor is within 0.3% of the exact energy. The cost grows with the cube of the number of operators.

Carrying the L = 16 certificate over to L = 20 as a starting point was no use: between the momenta of the smaller cell the matrices
have eigenvalues down to -0.03.

Restarting the refinement from the stored L = 16 certificate made it worse in three attempts (-0.68 to -19), so the first one was kept.

A practical point: making the matrices positive costs a tiny multiple of the identity. Paid at full size on the rare tail operators this
lost 0.02 at L = 10. Charging it to spare interaction energy (step 9) reduced the loss to about 1e-6.

## Not checked

- The checker shares the tables of `relax.py` with the search. They are tested as above. The referee's own implementation (`breaker/`) gives the same eight floors.
- The proof is double precision with counted rounding errors, not exact arithmetic.
- The best energies are taken from the registry.
