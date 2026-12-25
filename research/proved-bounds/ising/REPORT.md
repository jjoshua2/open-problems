# Floors for the transverse-field Ising squares

H = -sum Z Z over nearest neighbours - h sum X (Pauli matrices), energy per site. All floors are rounded down. `floors.csv` has the same numbers.

All 24 cells improve. "Cells used" are the small cells behind each floor: open corner, open strips closed to a ring, torus (p = ring, o = open); 8x8pp is a sum-of-squares certificate, the others are exact cells of 16 or 24 sites.

| Cell | Old floor | New floor | Best energy | Old gap | New gap | Cells used (corner, strip, strip, interior) |
|---|---:|---:|---:|---:|---:|---|
| TFIsing/square_64_O_3 | -3.1821768 | -3.1668742 | -3.1641990 | 0.568% | 0.085% | 4x6oo 4x6op 4x6op 8x8pp |
| TFIsing/square_64_P_3.05 | -3.2609801 | -3.2462676 | -3.2416420 | 0.597% | 0.143% | 8x8pp |
| TFIsing/square_100_O_3 | -3.1890848 | -3.1735987 | -3.1699812 | 0.603% | 0.114% | 4x6oo 4x6op 4x6op 8x8pp |
| TFIsing/square_121_O_2 | -2.4303384 | -2.4029135 | -2.4007602 | 1.232% | 0.090% | 4x4oo 4x6op 4x6op 6x4pp |
| TFIsing/square_121_O_2.5 | -2.7764432 | -2.7512691 | -2.7424364 | 1.240% | 0.322% | 4x4oo 4x6op 4x6op 6x4pp |
| TFIsing/square_121_O_2.8 | -3.0192399 | -3.0004728 | -2.9910640 | 0.942% | 0.315% | 4x4oo 4x6op 4x6op 6x4pp |
| TFIsing/square_121_O_2.9 | -3.1043070 | -3.0880263 | -3.0807525 | 0.765% | 0.236% | 4x4oo 4x6op 4x6op line(6x4pp at 2.8, 8x8pp at 3.0) |
| TFIsing/square_121_O_3 | -3.1916215 | -3.1760896 | -3.1721107 | 0.615% | 0.125% | 4x6oo 4x6op 4x6op 8x8pp |
| TFIsing/square_121_O_3.1 | -3.2810278 | -3.2682262 | -3.2645743 | 0.504% | 0.112% | 4x4oo 4x6op 4x6op line(8x8pp at 3.05, 6x4pp at 3.5) |
| TFIsing/square_121_O_3.2 | -3.3724376 | -3.3616033 | -3.3578536 | 0.434% | 0.112% | 4x4oo 4x6op 4x6op line(8x8pp at 3.05, 6x4pp at 3.5) |
| TFIsing/square_121_O_3.5 | -3.6538041 | -3.6434911 | -3.6411614 | 0.347% | 0.064% | 4x4oo 4x6op 4x6op 6x4pp |
| TFIsing/square_121_O_4 | -4.1333806 | -4.1218528 | -4.1207114 | 0.307% | 0.028% | 4x4oo 4x6op 4x6op 6x4pp |
| TFIsing/square_144_O_2 | -2.4371096 | -2.4114592 | -2.4096027 | 1.142% | 0.077% | 4x4oo 4x6op 4x6op 6x4pp |
| TFIsing/square_256_P_3.05 | -3.2609801 | -3.2462676 | -3.2395680 | 0.661% | 0.207% | 8x8pp |
| TFIsing/square_400_O_3 | -3.2031996 | -3.1875998 | -3.1819700 | 0.667% | 0.177% | 4x6oo 4x6op 4x6op 8x8pp |
| TFIsing/square_441_O_2 | -2.4697373 | -2.4529554 | -2.4521900 | 0.716% | 0.031% | 4x4oo 4x6op 4x6op 6x4pp |
| TFIsing/square_441_O_2.5 | -2.7985341 | -2.7791830 | -2.7734600 | 0.904% | 0.206% | 4x4oo 4x6op 4x6op 6x4pp |
| TFIsing/square_441_O_2.8 | -3.0343856 | -3.0179589 | -3.0073700 | 0.898% | 0.352% | 4x4oo 4x6op 4x6op 6x4pp |
| TFIsing/square_441_O_2.9 | -3.1178208 | -3.1029504 | -3.0928700 | 0.807% | 0.326% | 4x4oo 4x6op 4x6op line(6x4pp at 2.8, 8x8pp at 3.0) |
| TFIsing/square_441_O_3 | -3.2038816 | -3.1882848 | -3.1824300 | 0.674% | 0.184% | 4x6oo 4x6op 4x6op 8x8pp |
| TFIsing/square_441_O_3.1 | -3.2922596 | -3.2794994 | -3.2740601 | 0.556% | 0.166% | 4x4oo 4x6op 4x6op line(8x8pp at 3.05, 6x4pp at 3.5) |
| TFIsing/square_441_O_3.2 | -3.3828223 | -3.3724446 | -3.3667200 | 0.478% | 0.170% | 4x4oo 4x6op 4x6op line(8x8pp at 3.05, 6x4pp at 3.5) |
| TFIsing/square_441_O_3.5 | -3.6624179 | -3.6523421 | -3.6487300 | 0.375% | 0.099% | 4x4oo 4x6op 4x6op 6x4pp |
| TFIsing/square_441_O_4 | -4.1404078 | -4.1287272 | -4.1269400 | 0.326% | 0.043% | 4x4oo 4x6op 4x6op 6x4pp |

## Proof

**1. Mirror argument.** Cut a system between two columns: H = H_A + H_B - sum_i Z_i Z'_i, where site i' of the right column faces site i of the left one.
All matrices are real, so there is a real lowest vector, psi = sum C_ab |a>|b>, C = U s V^T with s >= 0. For real matrices A, B:
<A x B> = Tr(C^T A C B^T) = sum_kl s_k s_l a_kl b_kl with a = U^T A U, b = V^T B V, and a_kl b_kl <= (a_kl^2 + b_kl^2) / 2.
With A = B = Z_i on facing sites, -<sum Z Z'> >= half of its value in the state U s U^T plus half of its value in V s V^T. These are normalised states of the systems
that consist of A and its mirror image, and of B and its mirror image; <H_A> is the same in psi and, per copy, in U s U^T. Hence

    E(A|B) >= [E(A|A) + E(B|B)] / 2.

Nothing has to be turned as in the antiferromagnet, the coupling across the cut is already minus a sum of squares. The fields and all couplings inside A and B are arbitrary.
Two cuts at once (rings) work the same way if each part has at least two columns, so that no column touches both cuts.

**2. Open cells.** f(M): energy of M columns side by side, each an open chain of L sites. Cutting M = a + b gives f(a + b) >= [f(2a) + f(2b)] / 2. So f is concave on even numbers,
f(M + 2) - f(M) decreases to 2 s(L) with s(L) = lim f(M) / M, and f(M) >= f(m) + (M - m) s(L) for even M >= m, m even. For odd M take a = (M - 1) / 2, b = (M + 1) / 2:
f(M) >= [f(M - 1) + f(M + 1)] / 2 >= f(m) + (M - m) s(L). **So M may be odd, m may not.**
The same for strips, with the roles of the directions exchanged: s(L) >= s(m) + (L - m) e, where e is the energy per site of the infinite lattice. (Strips are inf over the length of E / length, because
leaving out the bonds between pieces and taking the even product state gives a trial energy: <Z> = 0 in the ground state of each piece. The order of the limits does not matter.) Together, for even a, b, m <= L and any L:

    E(L x L) >= C(a, b) + (L - b) s(a) + (L - a) [ s(m) + (L - m) e ]          C(a, b): energy of the open a x b cell.

**3. Rings lie below strips.** g(P): the strip closed to a ring of P columns, P even, P >= 4. Two cuts give g(a + b) >= [g(2a) + g(2b)] / 2 for a, b >= 2: g is concave on even P >= 4, and g(P) - s P -> has slope zero at
infinity, so G(P) = g(P) - s P does not decrease. Cut the open strip of 2n columns (n even) into its two outer quarters and its middle half: f(2n) >= [2 f(n) + g(2n)] / 2, so F(2n) >= F(n) + G(2n) / 2
with F = f - s M. Leaving out the L bonds between two halves gives f(2n) >= 2 f(n) - L, that is F(2n) >= 2 F(n) - L, so F(n) > L for one n would make F grow in proportion to the length, against f / M -> s. If G were positive somewhere,
F would pass every bound under doubling. So G <= 0: **s >= g(P) / P for even P >= 4**, and g(P) / P = s + G(P) / P does not decrease with P.
The same with columns that are rings themselves: **e >= E(P x P' torus) / (P P') for even P, P' >= 4, and the energy per site of even tori does not decrease when a side grows.** So a floor of the 8 x 8 torus holds for 16 x 16.

**4. Exact small cells** (`exact.cpp`, up to 24 sites). In the Z basis the off-diagonal elements of H are -h < 0 or 0. For a vector v with positive entries
E0 >= min_i (H v)_i / v_i, because the ground state f can be taken >= 0 and 0 <= (f, (H - m) v) = (E0 - m)(f, v) for m equal to that minimum. v comes from Lanczos and a few smoothing
sweeps; it need not be exact. Only the last loop is part of the proof; every quotient is lowered by (n + 8) 2^-52 times the sum of its terms, more than all rounding errors, and the total is rounded down to 1e-9.
The flip of all spins halves the vector: v is extended evenly, which is a positive vector of the full space.

**5. Sums of squares for tori** (`relax.py`, `solve.py`, `proof.py`, `certify.py`). The ground state is unique, real, even under the flip of all spins and has all lattice symmetries.
- Letters on a site, in the X basis r, l: n = |l><l|, + = |l><r|, - = |r><l|. X = 1 - 2n, Z = (+) + (-). A moment is the mean of a string of letters; a string, its transpose and all its lattice images have the same mean. The number of + and - is even.
- Sizes of moments. A string maps the space where its - and n sites are l onto the space where its + and n sites are l, so |mean| <= sqrt(P_in P_out) with the weights of the two spaces.
  With p a bound on the mean of n on one site: strings of n at most p; with a + or - and an n at most p / 2 (the two spaces are orthogonal and both inside l on that site); + and - without n at most p; only + at most sqrt(p); never above 1/2 with a + or -.
  p (`share`): E(h') <= E(h) + (h - h') sum <X> gives <X> >= [e(h') - e(h)] / (h - h') for h' < h, with a floor of e(h') from the 4 x 4 torus and a ceiling of e(h) from open 4 x 4 cells side by side (`small.txt`).
  p is 0.17 to 0.23 for h = 3.05 to 2.5 (the true value is near 0.06 at 3.05). With size 1 for every moment the floors were 0.0003 to 0.0012 lower.
- For operators O_a and momentum k the Gram matrix sum_r e^(ikr) <O_a^T T_r O_b> is positive. So is <O_a^T (H - E) O_b> = (<O_a^T [H, O_b]> + <[H, O_a]^T O_b>) / 2 (ground-state condition).
  Even and odd operators under the flip do not mix. Stationarity: <[H, A]> = 0.
- For positive matrices Z_k and real multipliers lam: energy = r_0 + sum_m r_m y_m + sum_k w_k tr(Z_k G_k) with r = c - (moments of Z) - B^T lam. So E / N >= r_0 - sum_m |r_m| (largest size of moment m).
  One momentum of each star is enough: only G_k >= 0 for the chosen k is used, with any weights. The real basis and the split under a mirror are also free choices.
- `proof.py` adds bounds for the rounding of every coefficient and compares each Z with C C^T from its Cholesky factor. The replay reads Z, lam and the scales from the file, lifts each Z by its rounding error and evaluates the identity. It uses no solver, and nothing depends on how Z was found.
- Operators (`CHOICE` in relax.py): strings are taken by their weight <O^T O> in the 4 x 4 ground state (mostly +, few n and -): singles, pairs (all distances for ++ and +-), triples of five shapes, squares, T shapes, a few longer all-plus strings.
  This basis is well scaled, because the state is close to a product of r. In Pauli strings the same solver did not converge.
- `check_exact.py` compares energy, stationarity (488 conditions) and all blocks with the exact ground state of 4 x 4 cells: agreement to 1e-14, least eigenvalue -8e-15.

**6. Lines in h.** The lowest energy is concave in h, so the straight line between floors at two other fields is a floor. It is used where it beats the field's own floor (written `line(...)` in the table).

## Files and replay

    python3 replay.py exact 16            # 4 x 4 cells (seconds)
    python3 replay.py exact               # all exact cells (24 sites: 20 to 30 s each, 0.3 GB)
    python3 certify.py replay             # certificates (half a minute and 2 GB each)
    python3 table.py                      # table and floors.csv from the stored floors
    python3 check_exact.py 4 4 1 1 3.05   # operator algebra against the exact ground state
    python3 check_columns.py               # column inequalities on exact energies (1 minute)
    python3 check_tables.py 4 4 1 1 200   # second implementation of products, commutators and symmetries, random entries (also 8 8 1 1 200)

`exact.txt`: exact cells (W, P, open or ring, h, floor of the total energy, Lanczos value). `small.txt`: 4 x 4 cells for the size bound p. `cells.csv`: benchmark cells with the registered floor and the best energy.
Search again: `python3 certify.py 8x8pp from=3 3.1`.

## What was tried and did not help

- The same relaxation with Pauli strings (1, X, Y, Z on 1 to 4 sites): correct, but badly scaled; after 600 steps on 4 x 4 the two sides were still -3.2548 and -3.3442 (exact -3.2590). With matrix units n, +, - scaled by their weight 280 steps are enough.
- All strings on pairs up to distance sqrt 5, lines, corners and squares (166 + 181 operators) instead of the choice by weight (187 + 232): about the same value.
- 6 x 6 torus at h = 3: after 100 steps between -3.2074 and -3.2056, weaker than 8 x 8 (-3.20234): the smaller cell costs more than the relaxation gains. Stopped.
- 8 x 8 torus at h = 2.8: after 150 steps -3.03909, not better than the exact 4 x 6 torus (-3.03889). In the ordered phase the relaxation loses more.
  At h = 2.9 the solver stood between -3.1189 and -3.1165 after 150 steps, but 130 steps of polishing did not yet bring the proved floor above the line between 2.8 and 3 (-3.12046). A longer run should.
- Corner 6 x 4 instead of 4 x 4: gains 0.00002 per site at 21 x 21. Strip of width 6 with a ring of 4 columns: worse than width 4 with a ring of 6.
- A warm start at h = 3.1 diverged at first: sums such as 0.1 + 0.1 + 0.1 - 0.3 left entries of 1e-17 in the tables and spoilt the solver's factor. Whole numbers are now added first. The certificates never depended on it.
- Repair steps after the search (`tidy`): with the first version of the tables they gave -3.20203 (h = 3) and -3.24600 (h = 3.05), 0.0003 better than the stored certificates. The corrected tables lead to other combined variables in `reduce.py`,
  for which the linear solve is inaccurate at these two fields (residual near 1), so the repair does nothing there. The stored certificates do not need it. A better scaled basis in `reduce.py` would recover the 0.01%.
- Polishing with moments of size 1: the floors stayed 0.0003 to 0.0012 below the value of the solver; the size bound above removed most of it.

## Where the rest of the gap comes from

- **Interior** (66% of the sites at 21 x 21). The floor of the 8 x 8 torus is -3.24627 at h = 3.05 against the Monte Carlo value -3.24164 of the same cell: the relaxation loses 0.143%. The step from 8 x 8 to larger cells costs another 0.064% there
  (16 x 16: -3.23957), less away from h = 3.05. Where only the exact 4 x 6 torus is used, its finite size is the whole loss (0.30% at h = 3.05 compared with 8 x 8).
- **Strips and corner** (34%). Going from rings of 4 to rings of 6 columns raised the strip by 0.18% at h = 3; what is left there I estimate at 0.05%, and the loss of the column inequality itself at 0.03% (both from extrapolated energies, not proved).
- Next steps with a real effect: more strings on five and more sites in the 8 x 8 relaxation, or a proved ground state of the 6 x 6 torus (1.2 x 10^8 symmetric states).

## Checks

- `check_columns.py`: every inequality of steps 1 to 3 on exact energies of cells up to 20 sites (width 1 to 4, open and ring columns, h = 1 to 4, odd lengths too): 1316 cases, none violated.
- `check_exact.py`: see step 5. `check_tables.py`: a second implementation with dictionaries gives the same Gram entries (products, commutators, symmetries) and energy for random moments, on 4 x 4 and on the 8 x 8 torus of the certificates (random entries of all four blocks, largest difference 7e-14).
  The stationarity rows are checked only against the exact 4 x 4 state.
- A separate Lanczos program gives the same energies for two 24-site cells (-75.9497797 and -67.5151028).
- Every floor is below the best known energy of its cell (`table.py` asserts it).

- Clean copy: all 49 exact cells, both certificates and the table came out as stored (`logs/replay.log`, 13 minutes on a busy core).

## Referee

A separate agent tried to break the proof and the table (`breaker/REPORT.md`). Verdict: sound, all 24 rows. It derived the mirror argument again and tested it on random systems and on exact cells, multiplied both certificates of the
8 x 8 torus out with its own program (its floors are -3.2023363 and -3.2462669, 4e-7 and 6e-7 above ours), computed every exact cell again and recomputed the table in exact fractions. Its conditions for other uses:

- corners and strips need even sides (the length L may be odd), rings and tori even sides of at least 4, and floors go only from smaller to larger tori;
- a line in h joins floors of the same quantity only, never a corner at one field with a strip at another.

Its hint for a better interior: the benchmark lists the exact energy of the 6 x 6 torus at h = 3, -3.2009085 per site. A proved floor close to it would beat the 8 x 8 certificate (-3.2023367) for all larger cells; it needs a positive vector for 36 sites.

## Not checked

- The floors of the 24-site cells come from double precision with bounds on all rounding errors, not from exact arithmetic.
- The best energies in the gap column are the benchmark's (variational or Monte Carlo), as listed in `cells.csv`.
