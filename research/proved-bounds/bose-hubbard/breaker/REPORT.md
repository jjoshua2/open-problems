# Attack on the Bose-Hubbard floors (independent referee, 2026-12-24/25)

## Verdict

**SOUND, all eight cells.** I found no mistake in the proof, the definition or the numbers. The eight values of `floors.csv` may be registered as they are.

| Cell | Floor per site | My value (80-bit, own code) | Best energy | Gap | Floor in the registry now |
|---|---|---|---|---|---|
| square_64_P_b64_U16.8 | -0.559217 | -0.5592167990 | -0.54783 | 2.1% | -0.802 |
| square_64_P_b64_U17 | -0.548319 | -0.5483184477 | -0.53804 | 1.9% | -0.79 |
| square_64_P_b64_U8.5 | -1.562108 | -1.5621079966 | -1.544668 | 1.1% | -1.7 |
| square_100_P_b100_U16 | -0.607178 | -0.6071776843 | -0.58972 | 3.0% | -0.85 |
| square_100_P_b100_U20 | -0.435383 | -0.4353820184 | -0.43329 | 0.5% | -0.66 |
| square_144_P_b144_U16.8 | -0.557237 | -0.5572365943 | -0.5432 | 2.6% | -0.802 |
| square_256_P_b256_U16.8 | -0.566026 | -0.5660257190 | -0.54191 | 4.5% | -0.802 |
| square_400_P_b400_U16.8 | -0.563174 | -0.5631739369 | -0.54182 | 3.9% | -0.802 |

## Flaws, none of them in a floor

1. The columns "Old floor" and "Old gap" of the author's table are out of date (-0.851, -0.841, -1.75, -0.902, -0.698). The registry already has the values in the last column above.
2. `replay.py` accepts wrong files. A certificate with a not-a-number multiplier gives "E/N >= NaN" and exit code 0, because `nan < value` is false. The L = 8, U = 17 file under the name
   `L16_U16.8` also passes, because size and U inside the file are never compared with the name. Both tried in a copy. The eight stored files are finite and belong to their names (checked).
   Cure: `if not replay(...) >= value`, and compare `meta` with the name.
3. Step 7: the condition <[H, X]> = 0 is idle. Its multiplier is 1e-22 to 1e-26 in all files, because 16 of its moments (such as E_32 E_33 E_01 on a line) are in no Gram entry. The floors rest
   on positivity, <n> = 1 and positive amplitudes only. True as written, but it should not be named as an ingredient.
4. The files cannot be read without `relax.py`: `tau` belongs to rows multiplied by 0.3 sqrt(orbit size). Without that factor L = 8, U = 16.8 gives -0.5592207. Worth a line in the report.
5. "The total allowance is about 3e-9" is only rounding and positivity. The payments of step 9 are 9.3e-3 per site at L = 16, 6.6e-4 at L = 12, 2.3e-5 at L = 20, 1.4e-5 at L = 10, U = 16.

## By hand

1. **State.** At fixed N the space is finite, H has only entries <= 0 off the diagonal and hops connect all configurations. So the ground state is unique and positive, and every lattice symmetry
   maps it to itself. Means are real, <X> = <X'>, <n> = 1 on each site. For L >= 8 each site has four different neighbours and every bond counts once.
2. **Site algebra** (recomputed from matrices): B'B = R, BB' = 4 E_33 + R + Q, B E_ab = 0, E_ab B = 0 unless b = 3, 1 = sum E_aa + Q. Products that leave the list (E_a3 B, QB, RB, BB, RR, B'Q)
   would be harmless: the true Gram matrix is positive, and Z is zero at the unknown entry. With the stored operator sets no such product occurs at all.
3. **Tail.** n(n-1) >= 3n for n >= 4 and U > 0. Right direction.
4. **Bounds by 1.** X commutes with letters on other sites and has norm <= 1, so <X R> <= <R> <= 1, <X B> <= <R>^(1/2), <X B_i' B_j> <= <R>. No other combination occurs in the eight tables.
5. **Gram blocks** are positive for a translation-invariant state; the constant couples at k = 0 only, with sqrt(N).
6. **Positive entries** are means of products of matrices with entries >= 0 in a positive state.
7. **Payments.** X = |a><b| gives <X> <= (<P_a> + <P_b>)/2, P_a is at most E_33, E_22 or E_00 of any one of its sites, <n> = 1 gives <E_00> = <E_22> + 2<E_33> + <R> - <Q>, and Q <= R/4.
8. **Rounding** in `proof.py`: the allowances for Z(k), for C C' and for the coefficients cover what I count.

## Definition

The registry's copy of the benchmark's metadata: t = 1, N_b = number of sites (64, 100, 144, 256, 400), boundary P, H = -t sum_<ij> (b_i'b_j + h.c.) + (U/2) sum n(n-1), listed totals = N times the paper's
energy per site. The paper's script (github.com/cqsl/lattice-bosons, `vmc.py`) uses `Fock(n_particles, N)` without `n_max`, a periodic `Hypercube` and `BoseHubbard(U=U)`: no cut-off of occupations.
With a cut-off the energies could only be higher, and the floors would still hold. According to the registry the benchmark has no verifier for this family yet. `series.py`: a linked-cluster sum over up to 4 bonds with
this H gives -0.426 at U = 20 and -0.512 at U = 17, on the way to the listed -0.433 and -0.538, so sign, U/2 and "per site" are right.

## Programs (all output in `results.log`)

- `export.py` writes the stored numbers as plain arrays Z[i, j, x, y]. It is the only program that imports the author's code (`small.py make` uses his solver).
- `own.py`, second implementation. Site operators are matrices on occupations 0 to 15, products are expanded from the matrices, every pair of operators at every distance is used (no orbits),
  sums are in 80-bit numbers, and Z(k) = d + C C' + error with |error| < d is shown for every momentum of the zone, so positivity is strict (least eigenvalues 2.4e-10 to 1.1e-9). Floors: table above.
- `states.py`, the identity "energy - constant = squares + density term + positive entries + rest" on explicit states of the real cell, by applying matrices to vectors. Six states per cell:
  random amplitudes that differ on every site (up to 7 bosons per site; positive, and with random signs), entangled 2 x 1 and 1 x 2 dimers, entangled 2 x 2 plaquettes (random signs; 4 bosons).
  All eight cells: off by 4.7e-14 at most, where the energies are 1.5 to 21 per site.
- `near.py`: plaquettes in their own ground state and the best uncorrelated state (six cells). Identity to 1.5e-14, energy above the floor, all moments between 0 and 1, every price of step 9 holds,
  the rest is never below minus the payment.
- `small.py`: 3 x 3 torus, 9 bosons, all 24310 states, own diagonalisation. Floors -0.676175, -2.652275, -3.250325 (own.py) below exact -0.674634, -2.647646, -3.243841 at U = 16.8, 4, 2;
  identity on the exact ground state to 3e-15; all bounds of steps 4 and 9 hold.
- `realspace.py`: whole 4352 x 4352 matrix of a block at L = 8 without momenta: same least eigenvalues.
- `mutate.py`: one entry changed by 1e-6 moves the identity by 6e-10 to 2e-8 (untouched: 2e-14); a diagonal entry lowered by 1e-6 fails positivity; BB' without Q: 3e-5; hopping wrong by 1e-6: 1.3e-7.
- Tampered certificates given to a copy of `proof.py`: the floor went down in all twelve cases.
- `replay.py` of the author: all eight floors confirmed.

## Suggestion, not reviewed by anybody

`tighter.py`: step 9 charges what is not covered at <E_22>, <E_33>, <R> <= 1. But in the ground state U <n(n-1)/2> = E/N + 4 <b_i'b_j> <= 4 (E <= 0 from one boson on every site), so
<E_22> + 3<E_33> + 1.5<R> <= 4/U. The same certificates then give **-0.558397 at L = 16** (gap 3.0% instead of 4.5%) and -0.556736 at L = 12, without any new search. Not part of the verdict.

## Not tested

- That the listed Monte Carlo energies are right. They only enter the gaps.
- The search (`solve.py`) and the author's `check_exact.py`; the proof does not depend on them.
- The identity was tested on states, not proved symbolically by a computer algebra system; the 80-bit sums are not exact rational arithmetic (margins 1e-10 against errors of 1e-12).
