# Referee report: dilute electron gas floors (3D and 2D)

(started 04:18 UTC, 25 Dec 2026; independent code, only the decimals in certs/ and certs2d/ were taken from the author)

**Verdict: SOUND.** Register 218 of the 219 listed floors exactly as listed (`verdict.csv`).
One row must stay out: `HEG3D/rect-3x3x2_36_P_18_18_10`. The new floor there (-0.07698983) is correct but worse than the registered -0.072767 (HEG3D-RECT-CAR).

## 1. The proof, derived again by hand

| Point | Result |
|---|---|
| identity (1), D^(0), self term | holds for every cell and N >= 1; constants N^2 D^(0)/(2 Omega) collect correctly |
| kinetic step (2) | boundary terms vanish on the torus, also with a twist, because only abs(psi)^2 is integrated by parts; no use of symmetry, spin or uniqueness |
| field t_i | real, term j = i is zero by q -> -q; div t_i = (N-1)L^(0)/Omega - sum L_per |
| Schur step (4) | S_i contains the self images R != 0 and Kb(0) = 1 >= K(0); where F_q = 0 also L^_q = 0; sign of f and omega plays no role (only L^2 = 4 pi K^ F) |
| choice of A_i | cross terms cancel; the gradient term +(3/32) (grad S)^2/S^2 is dropped with the right sign; S_i >= 1 + Kb(r_ij+R) for each single pair and image |
| closing with pairs | 1-(1+s)^(-1/2) concave and zero at 0, so subadditive; needs L^(0) >= 0 (true for all 15) and (N-1)/Omega <= n |
| 2D | factor 2 in the first cost term is right; T >= 0 in space (t_m >= 0) and T^ >= 0; T_per(0) with R = 0 is subtracted; L^(0) = 0 because L^ = q^2 l |
| Pauli part | (1-x) times the lowest N_up plus the lowest N_dn levels at Gamma; correct for unequal spin numbers and open shells |
| coinciding electrons | A_i is C^1 because p > 2; the potential identity holds almost everywhere; nothing else is needed |
| x <= 1 | true for every certificate and row used (exact decimals) |

No hidden assumption found.

## 2. Independent evaluation (`ref_floors.py`, 60 digits, cells from the benchmark's own unit vectors)

* cl, G, L^(0), K(0) agree with the values stored in the certificates to 6e-11.
* All 219 listed floors are <= mine with the same certificate. 181 agree in every digit. The other 38 are lower than mine: 32 by at most 1e-7 (T_F left out at x ~ 1, or one unit of rounding), five rect cells at rs 86.7 to 87.1 by 5e-6 to 6e-6 (T_F left out), triangular 16 by 4e-6 (simpler bound for T_per(0)).
* All floor_total entries equal N times floor.

## 3. Radial inequalities (`ref_radial.py`; mean value form on adaptively refined cells, own head and tail estimates)

ALL PASS, 21 of 21. Head r <= 0.002, tail r >= 11 (3D) and r >= 16 (2D) by monotone ratios. Rounding measured against 40 digits: at most 1.3e-14 of the sum of the terms, allowance 5e-13 (`ref_round.py`).

Smallest margins, located in 40 digits (`ref_margins.py`, `ref_qmargin.py`):

| certificate | strict check | smallest (D-P)/D | at r | smallest (Kb-abs K)/Kb | at r | smallest 1-L^2/(q^2 w2 K^) | at q | cells used |
|---|---|---|---|---|---|---|---|---|
| 3D rs10 | PASS | 1.05e-04 | 2.5069 | 6.00e-04 | 0.8738 | - | - | 41784 |
| 3D rs15 | PASS | 6.67e-05 | 2.4736 | 1.97e-04 | 1.8962 | - | - | 30256 |
| 3D rs20 | PASS | 2.16e-04 | 2.3179 | 2.33e-04 | 3.0243 | - | - | 29228 |
| 3D rs30 | PASS | 1.45e-04 | 2.1989 | 5.96e-04 | 1.2524 | - | - | 32004 |
| 3D rs40 | PASS | 7.79e-05 | 2.1670 | 1.98e-04 | 1.3141 | - | - | 33476 |
| 3D rs50 | PASS | 5.59e-05 | 2.1492 | 2.00e-04 | 1.3647 | - | - | 33012 |
| 3D rs60 | PASS | 1.21e-04 | 2.1299 | 1.12e-04 | 1.8203 | - | - | 32300 |
| 3D rs70 | PASS | 4.70e-05 | 2.1191 | 2.88e-06 | 1.4222 | - | - | 83948 |
| 3D rs80 | PASS | 7.07e-05 | 2.1054 | 1.98e-05 | 1.4569 | - | - | 50068 |
| 3D rs86.6 | PASS | 1.71e-05 | 2.0979 | 1.78e-04 | 1.8317 | - | - | 32080 |
| 3D rs90 | PASS | 1.48e-04 | 2.0972 | 1.14e-04 | 1.8340 | - | - | 31780 |
| 3D rs100 | PASS | 5.90e-05 | 2.0908 | 5.66e-04 | 1.8384 | - | - | 28812 |
| 3D rs110 | PASS | 4.39e-05 | 2.0841 | 1.95e-05 | 1.8411 | - | - | 39440 |
| 3D rs125 | PASS | 8.51e-05 | 2.0813 | 1.34e-05 | 1.5250 | - | - | 60176 |
| 3D rs200 | PASS | 1.58e-04 | 1.7499 | 6.36e-05 | 1.9013 | - | - | 30664 |
| 2D rs10 | PASS | 8.53e-04 | 1.1003 | 6.82e-04 | 1.1460 | 1.10e-03 | 7.025 | 67900 |
| 2D rs20 | PASS | 9.56e-04 | 1.4080 | 6.07e-04 | 1.6103 | 7.82e-04 | 8.334 | 43196 |
| 2D rs30 | PASS | 9.44e-04 | 1.3983 | 5.66e-04 | 1.6859 | 1.18e-03 | 6.862 | 42776 |
| 2D rs40 | PASS | 9.85e-04 | 1.6345 | 7.03e-04 | 1.4209 | 1.31e-03 | 6.457 | 43396 |
| 2D rs50 | PASS | 9.91e-04 | 1.6689 | 6.60e-04 | 1.7332 | 1.13e-03 | 6.503 | 38340 |
| 2D rs75 | PASS | 2.98e-03 | 1.7308 | 3.41e-03 | 1.7946 | 2.42e-03 | 7.834 | 35716 |

The author's spot check for rs100 ("smallest (D-P)/D 6.10e-04" on 800 random points) missed the true minimum 5.9e-05 at the kink r = 2.0908. It is still positive.

Broken on purpose (`broken_eps.log`): with eps 20% larger all six certificates tried fail (relative violation 0.20 to 0.32 of D). With eps 0.2% larger rs100 (3D) already fails; 2D rs75 still passes, as its margin allows.

## 4. Convention of the energy

Source: `qrec_verify/continuum.py`, `README.md` and `tests/test_continuum.py` of github.com/quantum-many-body-leaderboard/verifier (cloned 04:19 UTC).
E = -1/2 sum Lap + 1/2 sum_{i != j} phi(r_ij) + N xi/2 in hartree, energy per electron, phi with zero cell average, twist zero ("Gamma, the twist of every instance so far"), cell scaled to N 4 pi rs^3/3 or N pi rs^2.
This is the theorem's Hamiltonian, including the self term. Own code (`ref_local.py conv`):

* bcc -0.89592926/rs, fcc -0.89587362/rs, triangular -1.10610259/rs, square -1.10024442/rs, each with two splitting parameters and (bcc) three different cells.
* Hartree-Fock of sc 7+7 rs 1 = 0.606534328824 Ha, fcc 65+65 rs 30, bcc 27 polarised rs 5, triangular 13+13 rs 10, square 45+45 rs 30: total, kinetic, exchange and xi agree with the benchmark's reference values to 12 decimals.

## 5. Direct test of the local bound (`ref_local.py`, `local.log`)

W(R) = V + (eps^2/2) sum (div A - |A|^2), periodic images, sc, bcc, fcc, rect-3x3x2, square, triangular cells, N = 2 to 16; excess = W/N - floor in Ha/rs, must not be negative.
Identity (1) holds to 1e-10; div A agrees with finite differences to 3e-9; the Schur inequality holds.

| certificate | smallest excess | where | random and paired starts | minimisations |
|---|---|---|---|---|
| 3D rs 10 | 0.002151 | fcc crystal, N = 4 | positive | 45 |
| 3D rs 30 | 0.003267 | bcc crystal, N = 2 | positive | 60 |
| 3D rs 50 | 0.001756 | bcc crystal, N = 2 | positive | 47 |
| 3D rs 100 | 0.000956 | bcc crystal, N = 2 | positive | 72 |
| 3D rs 200 | 0.001169 | bcc crystal, N = 2 | positive | 56 |
| 2D rs 20 | 0.002198 | square crystal, N = 9 | positive | 450 |
| 2D rs 50 | 0.002616 | square crystal, N = 9 | positive | 474 |
| 2D rs 75 | 0.002349 | square crystal, N = 9 | positive | 528 |
| 3D rs 100, eps x 1.2 | **-0.000545** | bcc crystal, N = 2 | | 30 |
| 2D rs 75, eps x 1.2 | **-0.003418** | square crystal, N = 9 | | 336 |

So the test does notice a wrong certificate.

Sharper test (`ref_closure.py`, `closure.log`): the last line of the proof before D >= P is used, W >= N floor + sum (D-P)(r_ij+R) + (N/2) sum_{R != 0} (D-P)(R), also for clusters of up to 8 electrons inside one averaging radius. All 21 certificates, N = 2 to 8, six cell shapes, random, clustered, crystal and minimised configurations: the slack is never negative; smallest 0.000587 per electron (certs/rs15.json crystal).

Two electrons (`ref_two.py`, `two.log`): lowest singlet in plane waves (an upper bound of E0) lies above the floor for every certificate and cell shape, by 4 to 16% (example sc, rs 100: -0.824686/rs against -0.869862/rs).

## 6. Rows, names, registry

* 219 distinct rows; the two hold-back cells do not appear in floors.csv, floors2d.csv, cells.csv or cells2d.csv.
* All floors lie below the best known energies (`/tmp/progress.csv`).
* The author's table is out of date for the eleven rect-3x3x2 cells: they have had registered floors (HEG3D-RECT-CAR) since then. Ten of them improve, rs 10 does not. Correct count now: 218 rows gain, 79 of them first floors.
* Extra, not in the author's table: for `rect-3x3x2_36_P_18_18_10` certificate rs40 (x = 0.25) with T_F/N = 0.01159423 gives -0.07256534, slightly better than the registered -0.072767. Computed by this referee only (two evaluations); it needs a second check before use. The author leaves out T_F for this cell shape and for triangular cells, so rect rs 30 (-0.02676495) and the four rows triangular 16, 91, 169 at rs 30 and 91 at rs 40 also have a little left.
* The author's `replay.py` and `replay2d.py`, run on a copy, pass and reproduce floors.csv and floors2d.csv byte for byte.

## 7. Not tested

* My strict check uses double precision with a measured rounding allowance, not interval arithmetic or a proof assistant.
* Direct tests of the local bound cover N <= 16 (8 of the 21 certificates with minimisation, all 21 in the closure test with N <= 8).
* The best energies themselves were taken from the project's list.

## 8. Files

`verdict.csv`; programs `ref_floors.py`, `ref_radial.py`, `ref_margins.py`, `ref_qmargin.py`, `ref_round.py`, `ref_local.py`, `ref_closure.py`, `ref_two.py`, `ref_registry.py`, `ref_verdict.py`; their outputs `*.log`, `ref_floors.csv`.
