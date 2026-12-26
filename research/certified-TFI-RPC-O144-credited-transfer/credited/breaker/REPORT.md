# Referee report: transverse-field Ising squares (25 December 2026)

## Verdict

**All 24 rows of floors.csv may be registered as they stand** (`verdict.csv`). I found no error that changes a number.

| Claim | Verdict |
|---|---|
| Steps 1 to 3: mirror argument, concavity in the number of columns, odd lengths, rings below strips, energy per site of even tori, 8x8 -> 16x16 | SOUND |
| Step 4: exact cells by positive vectors | SOUND, every cell of the table computed again; floors proved again in whole numbers (section 4) |
| Step 5: sums of squares for the 8x8 torus at h = 3 and 3.05 | SOUND, own floors -3.20233633 and -3.24626695, above the claimed -3.20233672 and -3.24626758 |
| Step 6: lines in h, also between different cells | SOUND |
| Table | digit for digit from his cells; from my own cells and certificate floors alone every row comes out 5e-08 to 7e-07 above the claim |

Conditions to write next to every future use:
- m, a, b even (the length L may be odd); rings and tori with even sides >= 4; only from smaller to larger tori; straight cells; coupling -ZZ on nearest neighbours (or +ZZ on cells where turning one sublattice gives -ZZ).
- A line in h joins floors of the same quantity only (e, s(m) or one corner), never a corner at one field with a strip at another.

Remarks, none of them blocks registration:
1. `logs/replay.log` of the author shows a failed replay (-3.2726 against a stored -3.2460). It is older than the present certificates (02:35 against 02:39 and 02:40). In a clean copy with freshly compiled libraries
   `certify.py replay` gives the stored floors -3.24626758 and -3.20233672, and `table.py` gives identical files. Replace the old log.
2. The means count with their size bounds, not with 1. That is right (section 3), but the floors depend on it: with size 1 they would be -3.25120 and -3.20536. The bound on <n> uses `small.txt` and step 3, so step 3 enters the 8x8 row too.
3. `exact.cpp` skips a quotient that is not a number (`min(low, NaN)` keeps low). No floor is affected, all of them are proved again in whole numbers (section 4), but a test there costs nothing.
4. Room for improvement: the benchmark lists the exact 6x6 torus at h = 3, -115.2327073 = -3.2009085 per site. By step 3 this bounds e and all larger tori better than the 8x8 certificate (-3.2023367). It needs a positive-vector proof for 36 sites.

## 1. Steps 1 to 3 derived again

f(M): lowest energy of M columns side by side, open ends; g(P): the same closed to a ring; a column has L sites, open or itself a ring.

**Lemma.** H = H_A + H_B - sum_i Z_i Z'_i, H_A and H_B any real symmetric matrices. A real lowest vector exists (any one of the level). psi = sum C_ab |a>|b>, C = U s V^T, s >= 0.
<A' x B'> = Tr(C^T A' C B'^T) = sum_kl s_k s_l (U^T A' U)_kl (V^T B' V)_kl. For the coupling both factors are real, so each product x y <= (x^2 + y^2) / 2, and s_k s_l >= 0.
U s U^T and V s V^T are normalised vectors of A|A and B|B, with the same <H_A> on either copy. Sum: E(A|B) >= [E(A|A) + E(B|B)] / 2.
- Not needed: uniqueness, a sector, equal sizes of A and B, any sign inside A or B, evenness.
- Needed: real matrices, minus sign across the cut, facing sites joined one to one. With two cuts the facing pairs of both cuts are added; if a part has only one column, its mirrored ring is
  a pair of columns with doubled bonds, not a plain pair. Hence parts of at least two columns and rings of at least 4.

**Open cells.** a = n - 1, b = n + 1: f(2n) >= [f(2n - 2) + f(2n + 2)] / 2 for n >= 2, so the slope on even numbers falls to its limit 2 s, s = lim f(M) / M (exists: f is subadditive, because
the product of even lowest states has <Z> = 0). So f(M) >= f(m) + (M - m) s, m and M even. M odd > m: f(M) >= [f(M - 1) + f(M + 1)] / 2, both even, same right-hand side. m must be even, M need not be.

**Interior.** E(L x M) >= E(m x M) + (L - m) s(M) for each M; divided by M: s(L) >= s(m) + (L - m) e with e = lim s(M) / M = inf E(L x M) / (L M); the order of limits does not matter for an infimum over both.
The three steps together: E(L x L) >= C(a, b) + (L - b) s(a) + (L - a) [s(m) + (L - m) e]. The areas add up to L^2: a b + (L - b) a + (L - a) L. Every coefficient is >= 0, so floors may be put in.

**Rings.** Two cuts: g(a + b) >= [g(2a) + g(2b)] / 2, a, b >= 2; centre 2n >= 6, so g is concave on even P >= 4. |g(P) - f(P)| <= L, so G = g - s P is concave with G / P -> 0: G does not decrease.
Open strip of 2n columns (n even) = outer quarters | middle half: A|A = two open strips of n columns, B|B = ring of 2n columns: F(2n) >= F(n) + G(2n) / 2, F = f - s M.
F(2n) >= 2 F(n) - L keeps F <= L. G(P0) > 0 would give F(2^j n) -> infinity. So G <= 0: g(P) / P <= s, and g(P) / P = s + G(P) / P does not decrease in even P >= 4.
Columns that are rings: E(P x P') / (P P') does not decrease when one even side >= 4 grows; so 4x4 -> 8x8 -> 16x16, and all of them <= e. Correct.

## 2. Steps 1 to 3 by numbers (`lemma.py`, `external.py`, `formula.py`; own exact energies `ed.py`)

| Random systems, parts of 2 to 4 sites, different sizes | Systems | Violated | Least slack |
|---|---:|---:|---:|
| any real symmetric matrices, -ZZ across | 150 | 0 | +0.00033 |
| Ising, random couplings, X and Z fields, -ZZ across | 150 | 0 | +0.00001 |
| control: +ZZ across | 150 | 139 | -2.8 |

| Exact energies of all cells W x M up to 18 sites (W = 1 to 4 open, 3 and 4 closed; h = 0.7, 1.5, 2, 3.05, 4) | Cases | Violated | Least slack |
|---|---:|---:|---:|
| f(a+b) >= [f(2a) + f(2b)] / 2 | 250 | 0 | 0 |
| g(a+b) >= [g(2a) + g(2b)] / 2, a, b >= 2 | 165 | 0 | 0 |
| f(2n) >= f(n) + g(2n) / 2, n even | 50 | 0 | 0 |
| g(P) / P grows, P even >= 4 | 55 | 0 | 0 |
| f(M) >= f(m) + (M - m) g(P) / P, m even, any M | 3260 | 0 | 0 |
| open L x K from m = 2 | 30 | 0 | +0.0056 |
| control: a = 1 with two plain columns as "ring of 2" | 85 | 85 | -1.9 |
| f(M) >= f(m) + (M - m) g(P) / P with m odd (not proved) | 3760 | 0 | 0 |
| ring of 3 below ring of 4, g(3) / 3 <= g(4) / 4 (not proved) | 30 | 0 | +0.000004 |

("0" means below 1e-7: long chains far from the critical field.) Odd lengths are no working control here: a ferromagnet is not frustrated on odd rings, and I found no violation with odd m or a ring of 3. They stay outside the proof.

The table's formula against own exact energies (floors of C, s and e as in the table):

| h | Open cell | Exact total energy | Formula | Slack per site |
|---|---|---:|---:|---:|
| 3 | 4x5 | -62.8396052 | -62.8449216 | 0.000266 |
| 3 | 4x6 | -75.4927737 | -75.5032184 | 0.000435 |
| 3 | 5x5 | -78.6856769 | -78.7055551 | 0.000795 |
| 2 | 4x5 | -45.2368047 | -45.3206317 | 0.004191 |
| 2 | 4x6 | -54.6012171 | -54.7340047 | 0.005533 |
| 2 | 5x5 | -57.0803962 | -57.2453935 | 0.006600 |
| 4 | 4x5 | -82.0335864 | -82.0341142 | 0.000026 |
| 4 | 4x6 | -98.4962481 | -98.4972993 | 0.000044 |
| 4 | 5x5 | -102.6300756 | -102.6338026 | 0.000149 |

Outside numbers: the benchmark's exact open 4x4 energies agree with mine to 1e-13 (h = 2, 3, 3.5), so sign, Pauli units and open edges are right. Torus at h = 3: 4x4 -3.21551 <= 6x6 -3.20091 (benchmark, exact), and the 8x8 certificate lies below the 6x6 value.
Free-fermion rings of 4 to 40 sites: E / P grows and stays below the infinite chain. Open 12x12 (not on the list) at h = 2.5, 3, 3.5, 4: the formula stays 0.302%, 0.135%, 0.070%, 0.030% below the best energies.

## 3. The certificates of the 8 x 8 torus

Taken from the author: strings of the operators, matrices z, his basis W, scales, weights of the momenta, multipliers. Everything else is mine.

**By hand.** One-site letters n = |l><l|, + = |l><r|, - = |r><l|. For H psi = E psi: <A^T [H, B]> = <[H, A]^T B> = <A^T (H - E) B>, a positive form if E is the lowest energy of the whole space, also for odd operators.
Stationarity <[H, A]> = 0 for every eigenvector. On the torus with h > 0 the off-diagonal elements in the Z basis are -h and connect everything: the lowest state is unique and positive, so real, even, invariant.
Uniqueness is not even needed: the group average of the projector on the lowest level has the same properties, and all conditions are linear in it.
Sizes: a string s maps its "in" space to its "out" space, |<s>| <= sqrt(P_in P_out). Only n: <= p. + or - and an n: the two spaces are orthogonal and inside "l at that site": <= p / 2. Both + and -: each space has an l: <= p.
Only + (or only -): <= sqrt(p). With any + or - never above 1/2. p bounds <n>: with the state at h as trial state at h' < h: E(h') <= E(h) + (h - h') <sum X>, a floor for e(h') from the 4x4 torus (allowed by step 3) and
a ceiling for e(h) from open 4x4 cells side by side (<Z> = 0 in each). All correct for the 8x8 torus.
By numbers (`sizes.py`): 24,000 means in random even states of 6 sites, none above its bound, largest ratio 0.77 to 1.00. <n> in the 4x4 torus is 0.0625 at h = 3.05, the bound 0.166.

**By own expansion** (`extract.py`, `verify.py`, `expand.cpp`). All 22 million products over all pairs and all 64 shifts, no use of symmetry between pairs; commutators from products, bond by bond; names of strings from all 1024 images.
The algebra agrees with dense matrices on 3000 random pairs, the names with an explicit list of the images. Positivity is tested on the final form X_ab(r) itself, by its Fourier transform at all 64 momenta.

| h | r_0 | paid for the rest | least eigenvalue of the forms | <n> <= | own floor | claimed |
|---|---:|---:|---:|---:|---:|---:|
| 3.05 | -3.2456476043 | 6.193e-04 | -2.0e-15 | 0.16597 | **-3.2462669482** | -3.24626758 |
| 3 | -3.2019518245 | 3.845e-04 | -1.9e-15 | 0.17732 | **-3.2023363250** | -3.20233672 |

All coefficients (316,254 at 3.05, 316,265 at 3) agree with the author's to 1.0e-14. Mine is slightly higher because he adds 1e-6 to p and larger rounding terms. Double precision can move my floors by at most 1.3e-9 (`margin.py`: errors of the Fourier transform and the eigenvalues), against margins of 4e-7 and 6e-7.

**On explicit states** (`states.py`, `states.cpp`): random even states of 25 to 47 configurations (3x3, 2x5, 4x4 patches, 9 sites anywhere), every mean by applying the strings to the state, averaged over the 512 symmetries, no string algebra at all.
E / N = r_0 + sum r_m <s_m> + forms + multipliers holds with a miss of 2e-15 to 5e-13 (8 states, 4 for each field; `states_dense.py`: 4 more with 20 to 32 of the 64 spins turned). Controls: one entry of each of the four forms + 1e-4, one multiplier x 1.01, h + 0.001 give misses of 3e-7 to 9e-4.

## 4. Exact cells

By hand: with off-diagonal elements <= 0 the lowest vector can be taken >= 0, so 0 <= (f, (H - m) v) = (E0 - m)(f, v) for m = min_i (H v)_i / v_i, and (f, v) > 0. The minimum runs over every configuration of the half space with the last spin up;
turning that spin is turning all others, v extended evenly is positive on the full space. A ring of 4 counts each bond once (own bond lists from sets of pairs: 24, 32, 38, 42, 48 bonds). Rounding goes downwards and covers h = 3.05 not being a binary number.

`ed.py` (own Lanczos and own positive vectors, `compare.py`): all 24-site cells behind the table and all 4x4 cells of exact.txt and small.txt, 64 lines: energies agree to 3.5e-9, every floor of his lies below my own floor (by 5.7e-07 to 2.1e-06 for the 24-site cells below).

| Cell | h | His Lanczos | My Lanczos | His floor | My floor |
|---|---|---:|---:|---:|---:|
| torus 4x6 | 3.05 | -78.035960869 | -78.035960868 | -78.035961609 | -78.035961043 |
| 4 open x ring of 6 | 3 | -75.949779699 | -75.949779697 | -75.949780996 | -75.949779847 |
| open 4x6 | 3 | -75.492773702 | -75.492773698 | -75.492774945 | -75.492773865 |
| 4 open x ring of 6 | 2.5 | -65.269526970 | -65.269526970 | -65.269528431 | -65.269527033 |
| 4 open x ring of 6 | 2.8 | -71.558491013 | -71.558491013 | -71.558492394 | -71.558491197 |
| 4 open x ring of 6 | 2.9 | -73.740696624 | -73.740696625 | -73.740698818 | -73.740696713 |
| 4 open x ring of 6 | 3.1 | -78.180107039 | -78.180107041 | -78.180109217 | -78.180107140 |
| 4 open x ring of 6 | 3.2 | -80.427624224 | -80.427624224 | -80.427625741 | -80.427624312 |
| 4 open x ring of 6 | 2 | -56.480236685 | -56.480236684 | -56.480238135 | -56.480236951 |
| 4 open x ring of 6 | 3.5 | -87.246880317 | -87.246880318 | -87.246881969 | -87.246880340 |
| 4 open x ring of 6 | 4 | -98.779109564 | -98.779109566 | -98.779110808 | -98.779109655 |
| torus 4x6 | 2.5 | -67.515102840 | -67.515102840 | -67.515104664 | -67.515102969 |
| torus 4x6 | 2.8 | -72.933435394 | -72.933435397 | -72.933436602 | -72.933435531 |
| torus 4x6 | 2 | -60.273330038 | -60.273330039 | -60.273331339 | -60.273330137 |
| torus 4x6 | 3.5 | -87.899746850 | -87.899746851 | -87.899748364 | -87.899746899 |
| torus 4x6 | 4 | -99.276078111 | -99.276078110 | -99.276079513 | -99.276078179 |

`xbasis.py`: the same lowest energies from a different matrix (X basis, every bond a double flip, the field diagonal):
4 open x ring of 6, h = 3: -75.9497796974; torus 4x6, h = 2.5: -67.5151028399; open 4x6, h = 3: -75.4927736984.

`integers.py`: his floors proved without any rounding: v in whole numbers, (d_i - m) v_i >= h f_i tested for every configuration in 128-bit integers:
all 30 lines with 16 sites, and 15 of the 15 cells with 24 sites that the table uses (strip: h = 2, 2.5, 2.8, 2.9, 3, 3.1, 3.2, 3.5, 4; corner: h = 3; torus: h = 2, 2.5, 2.8, 3.5, 4): no violation among all 32,768 or 8,388,608 configurations. Control: a value 2e-6 above the lowest energy fails.

His program, compiled again in the clean copy: 4x6 open 1 0 h 3: -75.949780996 (stored -75.949780996); 4x6 open 1 0 h 3.2: -80.427625741 (stored -80.427625741); 4x6 open 0 0 h 2.8: -72.933436602 (stored -72.933436602); 4x6 open 1 1 h 3: -75.492774945 (stored -75.492774945).

## 5. Lines in h and the table

E0 is concave in h as a minimum of straight lines; so are s(m) and e as infima. A line may join floors from two different cells if both bound the same quantity at their fields: here e at 2.9 (4x6 torus at 2.8, 8x8 at 3), at 3.1 and 3.2 (8x8 at 3.05, 4x6 at 3.5). Correct.

`recompute.py`: own formula in exact fractions, all even a, b, m, all lines.

| Cell | Claimed floor | My formula, his cells | My formula, my cells and certificates | Best energy | Verdict |
|---|---:|---:|---:|---:|---|
| TFIsing/square_64_O_3 | -3.1668742 | -3.1668741166 | -3.1668739833 | -3.1641990 | register |
| TFIsing/square_64_P_3.05 | -3.2462676 | -3.2462675800 | -3.2462669492 | -3.2416420 | register |
| TFIsing/square_100_O_3 | -3.1735987 | -3.1735986519 | -3.1735984802 | -3.1699812 | register |
| TFIsing/square_121_O_2 | -2.4029135 | -2.4029134911 | -2.4029134397 | -2.4007601 | register |
| TFIsing/square_121_O_2.5 | -2.7512691 | -2.7512690940 | -2.7512690339 | -2.7424364 | register |
| TFIsing/square_121_O_2.8 | -3.0004728 | -3.0004727321 | -3.0004726784 | -2.9910640 | register |
| TFIsing/square_121_O_2.9 | -3.0880263 | -3.0880262223 | -3.0880260843 | -3.0807525 | register |
| TFIsing/square_121_O_3 | -3.1760896 | -3.1760895555 | -3.1760893681 | -3.1721107 | register |
| TFIsing/square_121_O_3.1 | -3.2682262 | -3.2682261217 | -3.2682258463 | -3.2645742 | register |
| TFIsing/square_121_O_3.2 | -3.3616033 | -3.3616032358 | -3.3616030245 | -3.3578535 | register |
| TFIsing/square_121_O_3.5 | -3.6434911 | -3.6434910356 | -3.6434909683 | -3.6411613 | register |
| TFIsing/square_121_O_4 | -4.1218528 | -4.1218527541 | -4.1218526998 | -4.1207114 | register |
| TFIsing/square_144_O_2 | -2.4114592 | -2.4114591011 | -2.4114590500 | -2.4096026 | register |
| TFIsing/square_256_P_3.05 | -3.2462676 | -3.2462675800 | -3.2462669492 | -3.2395680 | register |
| TFIsing/square_400_O_3 | -3.1875998 | -3.1875997006 | -3.1875994314 | -3.1819700 | register |
| TFIsing/square_441_O_2 | -2.4529554 | -2.4529553430 | -2.4529552927 | -2.4521900 | register |
| TFIsing/square_441_O_2.5 | -2.7791830 | -2.7791829972 | -2.7791829318 | -2.7734600 | register |
| TFIsing/square_441_O_2.8 | -3.0179589 | -3.0179588993 | -3.0179588513 | -3.0073700 | register |
| TFIsing/square_441_O_2.9 | -3.1029504 | -3.1029503213 | -3.1029501482 | -3.0928700 | register |
| TFIsing/square_441_O_3 | -3.1882848 | -3.1882847748 | -3.1882845002 | -3.1824300 | register |
| TFIsing/square_441_O_3.1 | -3.2794994 | -3.2794993097 | -3.2794989096 | -3.2740600 | register |
| TFIsing/square_441_O_3.2 | -3.3724446 | -3.3724445609 | -3.3724442522 | -3.3667200 | register |
| TFIsing/square_441_O_3.5 | -3.6523421 | -3.6523420382 | -3.6523419742 | -3.6487300 | register |
| TFIsing/square_441_O_4 | -4.1287272 | -4.1287271679 | -4.1287271141 | -4.1269400 | register |

## 6. Not tested

- The best energies in the gap column are quoted, not computed. They were used only as a test (every floor lies below).
- The certificate search (`solve.py`, `reduce.py`, `polish.py`): not read closely, nothing depends on it.
- No exact energies above 25 sites of my own. The step 8x8 -> 16x16 rests on the proof in section 1, tested on cells up to 24 sites and on the 6x6 value.
- My certificate floors use double precision with an error bound by hand, not interval arithmetic.
- Order of work: I read the author's report before I derived the steps again; the rules asked for the reverse. Every step in section 1 is derived without it.
- Checks of a few seconds ran beside my one long program several times.

## 7. How to run

    mkdir -p /tmp/ising_ref/mine; cp logs/ed_cells.json /tmp/ising_ref/mine/ed24.json        (my cells; or make them again with ed.py)
    python3 extract.py COPY_OF_ising 3.05 /tmp/ising_ref/mine/cert_3.05.npz; python3 verify.py /tmp/ising_ref/mine/cert_3.05.npz; python3 margin.py 3.05
    python3 states.py 3.05 4; python3 states_dense.py 3.05; python3 sizes.py; python3 external.py; python3 formula.py 3 2 4
    python3 ed.py OUT.json 4 6 0 1 3; python3 compare.py; python3 recompute.py; python3 integers.py 24; python3 lemma.py random; python3 lemma.py lattice
    (libraries: g++ -O3 -march=native -shared -fPIC -o /tmp/ising_ref/mine/NAME.so NAME.cpp for flip, expand, states, xbasis, integers)

Files that were checked (SHA-256 in `logs/checked_files.sha256`): floors.csv, exact.txt, small.txt, cells.csv, both certificates, floors.json, table.py. If one of them changes, this report no longer covers it.
