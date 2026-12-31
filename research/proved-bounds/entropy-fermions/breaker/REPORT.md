# Referee report on `entropy-fermions/` (Hubbard and t-J floors from one cluster and one entropy condition)

2026-12-25, 01:21 to 02:40 UTC. The author's code was not edited; where it ran, it ran from a copy in `/tmp/ef_ref/copy`. My programs take from the author only the data of the
certificate files (sites, weights, overlaps, X, T, mu) and one matrix L per certificate, except `rounding.py`, `rerun_check.py` and `more_steps.py`, which call check.py on purpose.

## Verdict

**SOUND.** I found no mistake in the proof, in the geometry of any listed cell, in the conventions, or in the numbers. All 167 floors of `floors.csv` are valid.
`verdict.csv` has one line per cell: **112 cells: register** (29 of them first floors), 5 of the 117 "better" ones not: four trial cells, and square_100_P_50_8, whose registered floor is better by now (-0.567239).
The other 50 rows are valid but do not beat the registry (its files of 02:26 and 02:30 UTC). The column `floor_to_register` is empty on every row that is not to be registered.

| Claim | Verdict |
|---|---|
| E0/V >= value + mu n, 13 certificates, every P and PA cell with sides >= 5 (tj04: >= 7), the 18- and 26-site tori (not tj04) and the 50-site tori, every density, every N_up, N_dn | SOUND |
| Weak monotonicity for electrons, averages, antiperiodic seams | SOUND |
| Open cells through mirrored copies, seam term (J/8) sum m_i n_i^2 with its minimum | SOUND |
| "PO": the first side is the periodic one | SETTLED: RULES.md 2.1 of the benchmark, "`PO` is periodic along W" |
| t-J Hamiltonian, sign of J n n / 4, holes, J, energy per site, sign of t2 | SETTLED, all as the author has them |
| Lines between couplings; chain_24_O_10_8 from an infinite chain | SOUND |
| Rounding in check.py; floors rounded down | SOUND |

## Values of the certificates (`refeval.py`)

-T ln lambda_max(Y) with my own path states (Clebsch-Gordan), my own fermion signs, my own reader of the file. `test_refeval.py`: against Kronecker products of 4^3 to 4^5 states
(states, S^2, hopping, exchange, operators carried to other sites, symmetries, the whole floor with a random L): 1e-12 or better.

| certificate | check.py | mine, same L | check.py lies below by |
|---|---:|---:|---:|
| tj04 (10 sites) | -2.2281138 | -2.2281135210 | 2.8e-7 |
| tj04_box8 | -2.2714982 | -2.2714979938 | 2.1e-7 |
| tj033 | -2.6332525 | -2.6332523988 | 1.0e-7 |
| tj035 | -2.4580736 | -2.4580733027 | 3.0e-7 |
| chain_U8 | -1.6267540 | -1.6267512597 | 2.7e-6 |
| U12 | -2.7306303 | -2.7306296710 | 6.3e-7 |
| U12_tm03 | -2.5707632 | -2.5707631406 | 5.9e-8 |
| U8 | -2.6074073 | -2.6074065499 | 7.5e-7 |
| U8_tm02 | -2.3266471 | -2.3266468662 | 2.3e-7 |
| U8_n1 | -4.5797061 | -4.5797059635 | 1.4e-7 |
| U15_7 | -2.6673100 | -2.6673098665 | 1.3e-7 |
| U8_tm03_7 | -2.2626570 | -2.2626568768 | 1.2e-7 |
| U12_tp025_7 | -3.3060449 | -3.3060447563 | 1.4e-7 |

So the six certificates that occupation.py never saw (tj04, U12, U8_tm02, U8_n1, tj033, U8_tm03_7) are confirmed too. Where L was not in `build/` (the t-J ones, U12, chain_U8) check.py made it again here: all printed the floors of the table.

- My own L, iterated from L = 0 (`refeval.py NAME --iterate STEPS`, logs `own_L_*.log`; the author's L is not read): tj04_box8 -2.2714820 after 45 steps, tj04 **-2.2275902** after 32 steps (at n = 7/8: -0.708765).
  Both are better than the table, so the claimed floors follow from the cluster, its weights, T, mu and X alone. For tj04 the author's 14 steps give away 5.2e-4 (see "More steps" below).
  Weights below 1e-7 must be cut off alike in all sectors: with a cutoff for each sector my first runs of tj04 still stood at -3.1 after 20 steps (valid, but useless).
- From the other side: the state e^M / Z of a certificate, evaluated from K itself and its two entropies, must lie above the floor. It does, by 1.7e-5 (tj04_box8), 2.9e-5 (tj035), 1.1e-4 (tj033), 3.5e-5 (chain_U8),
  7.4e-4 (U15_7), 1.4e-3 (U8_tm03_7), 1.8e-3 (U12_tp025_7) and 6.0e-4 (tj04). So the Gibbs and Lieb steps hold and little is lost in them.
- Exact solution of the infinite Hubbard chain (Lieb-Wu, `liebwu.py`) at 60 densities: the line of chain_U8 stays below it everywhere, closest 0.0086 at n = 0.841. At n = 5/6: exact -0.577554, floor -0.586337.

## Proof, derived again by hand

1. **Weak monotonicity.** Put the modes in the order A, c, iA. A state with definite electron number (or any even state) gives a matrix on the ordered product of site spaces (C^4, or C^3 for t-J) whose partial traces reproduce all even
   operators of A, Ac, c iA and iA: a string of signs only appears in odd operators, and their means vanish. So S(Ac) + S(c iA) >= S(A) + S(iA) is the usual inequality. The entropy does not depend on the order of the modes (a diagonal unitary).
   It needs A, c, iA disjoint on the cell for each orientation, and nothing else: no uniqueness, no symmetry, no N_up = N_dn.
2. **Average.** The frames g run over translations of the cell times 8 point operations. For any lattice operation h, g -> g h permutes them modulo periods of the cell, because periods act from the left. Hence the mean of X(R) - X(hR) vanishes,
   the mean of S(iA c) - S(iA) equals that of S(Ac) - S(A), and the mean marginal is invariant under the symmetries of C, also on cells without the symmetry of the square. An antiperiodic seam is a sign per site of the frame (a period changes all of them together,
   which even operators do not see). S(c|A) is concave, so averages over g, over degenerate states and over spin rotations keep it >= 0. Rotated states keep N and are even.
3. **Energy.** Weights: site terms 1, nearest bonds 2, diagonal bonds 2, exactly (fractions). tr K rho = E0/V. Every neighbour pair is one bond of the cell because all sides are >= 5 (or the tilted cells, checked).
4. **Gibbs, Lieb.** tr K rho - mu n - T S(c|A) = T [tr rho ln rho - tr rho (M - L + ln rho_A)] >= -T ln tr e^(M - L + ln rho_A) >= -T ln lambda_max(Y). tr rho M may be averaged over the symmetries of C because rho is invariant. Any L, any T > 0. n enters only through mu n.
5. **Open cells.** Creation operators of the copies one after the other: a hop between copies changes their electron numbers, so its mean is 0; S.S has mean 0 under independent rotations; -J n_i n_j / 4 stays, with n_i = n_j for mirror images. Every seam bond belongs to two copies:
   E_open >= V floor + (J/8) sum m_i n_i^2. The least value over 0 <= n_i <= 1 with sum N is n_i = min(1, t / m_i), interior sites full. Every torus of copies has sides >= 8 (O) or 6 x 32 (PO, t-J).
6. **Couplings.** E0 at fixed electron numbers is a minimum of linear functions of (U, t2) and grows with U. A chord between floors of the same cell and the same electron numbers is a floor.

## Tests with states (`states.py`, `run_states.py`; a test must notice an error)

- `wm_even.py`: 120 random even states of 5 sites (electron number not fixed, complex, mixtures of 1 to 3), marginals defined by mean values of products of c and c' alone, scattered sites, with and without double occupancy: S(Ac) - S(A) + S(cB) - S(B) >= 0, exactly 0 for pure states.
  With B overlapping A it falls to -0.72.
- 9 and 10 sites, t-J and Hubbard with t2, all signs of the seams, N_up != N_down, closed and open shells (mixtures and single states), excited and random states, 100 states in all (`logs/states_small.log`):
  |tr K rho - E/V| at most 9e-16; S(Ac) - S(A) + S(c iA) - S(iA) >= 0 for every single orientation (0 for pure states that fill the cell); tr K rho - mu n - T S(c|A) above the floor. No violation.
- 18 sites (tj04_box8, U15_7), 25 sites (tj04; the smallest torus on which it fits), and real cells 8 x 8 P and PA, 6 x 8 PA, 8 x 10 P with 2, 48, 63, 80 or 94 electrons (tj04, U8_tm02, U12_tm03): identity to 3e-15. In single orientations the overlap terms are not small (`single_x.py`: -0.11 to +0.12 on 10 sites, up to 0.019 on 5 x 6 PA, 0.008 on 8 x 8 PA); only their mean vanishes (1e-17).
- Two sites of one image Q exchanged: misses by 6e-4. Signs of the reordering left out: misses by 3e-4.
- Open patches (`open_test.py`): the product state of mirrored patches, all signs explicit, has the energy copies x (E_open - seam term) to 4e-14 (t-J 3 x 2 PO, 2 x 2 O; Hubbard 3 x 2 PO).
  E_open >= E0(torus) / copies + least seam term in 17 exact cases (t-J with J = 0.4 and 2, U = 8).

## Geometry and conventions

- `geometry.py`, integers, own code: A, c, iA are 19 different sites for tj04 (15 or 13 for the others) and stay different on every torus with sides >= 7 (>= 5), in all eight orientations, and on every cell of the table. tj04 does not fit 18 and 26 sites; the table uses tj04_box8 there. Overlaps are lattice symmetries.
- `conv.py`: names, boundaries, electron numbers (N_up + N_dn = V - h), U, t2, J, nn_term and "no further parameters" of all 167 rows agree with the benchmark's instance files.
- t-J in the benchmark (`qrec_verify/tj.py`, RULES.md 2.1): H = -t sum P (c'c + h.c.) P + J sum_<ij> (S_i.S_j - n_i n_j / 4), S = sigma / 2, each bond once, t = 1; stored totals, per site E / N. 18 sites = (3, 3), 26 = (5, 1). Hubbard: -t2 on diagonals, +U n_up n_down, no shift.
- PO: 6 x 16 t-J is "16 x 6 cylinder, periodic along the 6-site direction"; 4 x 16 and 4 x 8 Hubbard are "periodic around the 4-site circumference".

## Table (`table.py`, `po_momenta.py`)

Own parser, own free energies from real-space matrices (open shells included), own water filling in fractions, a linear program over all proved points of a cell. Every printed floor lies below my value (by 1.2e-8 to 1e-6 where the same certificates are used). None is above any
energy in the benchmark's files. The box4 certificates of `../fermions` are positive at every momentum of the 4 x 32 and 4 x 16 tori (least eigenvalue 6e-6), which its referee had not checked for 4 x 32.

## Rounding and reproducibility

- check.py read line by line: every new item (sqrt 2, mu, tr_c 1 = 3 or 4) is counted, the bounds go the right way, the last step rounds down. `rounding.py`: exponent M built again in 80-bit arithmetic by my code: the true error is at most 0.09 of his bound (small certificates), 0.009 for tj04_box8.
- Another machine: check.py run again from the copy printed the same seven digits for tj04, tj04_box8, tj033, tj035, chain_U8 and U12 (`logs/check_rerun.log`). With the kernels of an older processor (`OPENBLAS_CORETYPE=Sandybridge`, `logs/check_sandybridge.log`)
  tj04 moved by -2e-7, U12 by +2e-7, U8_tm03_7 by -1e-7, tj033 and tj035 not at all; with `Haswell` (`logs/check_haswell.log`) U15_7 by +3e-7 and U8_n1 by +1.8e-6 (the author saw up to 8e-7 for U15_7). The largest shift seen is 1.8e-6: **1e-5 of slack is enough**, and `verdict.csv` includes it wherever a certificate of this folder is used (weighted on lines; none for floors that come from `../fermions` alone).
  Better in the long run: store L with the certificate. In single precision, lower triangles only (about 5 MB for each large certificate), it gives the same floor: change 0 in ten digits for tj04, 5e-9 for tj04_box8 (rounded to steps of 2^-10: 1.6e-5 and 4e-4, too coarse).

## More steps for tj04: a higher floor for nothing

`tj04.npz` has no entry `steps_L`, so check.py stops after 14 steps. With 30 steps (`more_steps.py`, run on the copy) the same check.py proves **-2.2276086** instead of -2.2281138: 8 x 8, eight holes **-0.708784** instead of -0.709289, every tj04 cell 5.05e-4 higher.
My own L gives -2.2275902, and no L can give more than -2.2275110 with these K and T (the state e^M / Z above). `tj04_30_steps.csv` lists the cells. To use them, store `steps_L = 30` in the certificate and run replay.py again; `verdict.csv` keeps the floors as claimed.

## Flaws, none of which touches a floor

- L is not stored, so the last digits of a floor depend on the machine (up to 2e-6 seen).
- The count "117 better" is out of date (112 now, plus the four trial cells).
- Seven more cells of the benchmark are covered but not listed, all without a floor so far (`extra.csv`): Hubbard square_64_PO_32_8 (-0.579717), square_16_O_7_8, square_16_O_8_8, square_288_P_120_2, _4, _6 and tJ/square_16_O_h2_J0.4.

## Not tested

- The numbers of `../fermions` used as ends of six lines (t2 = -0.35 to -0.45) and three (U = 6): taken from the report of its referee (all 159 floors SOUND).
- Accuracy of exp, sinh and sqrt in the library (assumed by the author, and by me).
- Other kernels for U8, U8_tm02, U12_tm03 and U12_tp025_7; more steps for U12, which also stops after 14.
- Rounding bounds in 80 bits for the large certificates; my values are ordinary double precision (three programs agree to 1e-9).
- The search, "What failed" and the table of best shapes.

## Files

`refeval.py` evaluator (`python3 refeval.py NAME --L L.npz` or `--iterate STEPS`), `test_refeval.py`, `sensitivity.py`, `rounding.py`, `liebwu.py` values; `geometry.py`, `smallcells.py`, `conv.py` cells and conventions; `states.py`, `run_states.py`, `single_x.py`, `wm_even.py`, `open_test.py` states; `table.py`, `po_momenta.py`, `extra.py`, `missing.py`, `tj04_30_steps.py` tables; `rerun_check.py`, `more_steps.py` the author's check.py from a copy, as it is and with more steps; `logs/` output.
Scratch folders they expect: `/tmp/ef_ref/copy/entropy-fermions` (copy of the author's folder), `/tmp/ef_ref/L` (L of all certificates: `rerun_check.py`, or `build/*_L.npz`), `/tmp/ef_ref/official/verifier` and `lb` (the benchmark's two public repositories),
`/tmp/brk_c` (copy of `../fermions` with the .res files of its replay), `/tmp/ri2` (the registry, as of 02:26 to 02:30 UTC).
