# Two-body response on paired Hubbard states

`psi(x) = J(x) Pf[R F R^T] (c0 + sum_k c_k f_k(x))`: the paired conditioned-backflow state of `X-hubbard-pairing-term` (`ppf.cpp`) times the two-body response of N-04, with the anomalous contractions that pairs bring.
Formulas at the top of `prf.cpp`. A move updates all local contractions by one small matrix, as in the determinant version.

Put these files over `research/hubbard-backflow` on branch `claude/project-thread-oztfqa` (4edbd3b0; `cbf`, `ppf`, `pstart` and `pairtrain` here also know antiperiodic edges), and `lfit.py`, `fit.py` of `research/hubbard-response` (0bc001e9) on the path. `bash build.sh hubbf pbf tbf cbf ppf prf`.

    python3 test_prf.py paired.npz one_body.pkl           # contraction rules in Fock space, features operator by operator, moves, local energies, sampler
    python3 pfeat.py state.npz features.npz 20 128 60 22  # features of 20 x 128 samples of the paired state
    python3 pfitsave.py state.npz out.npz 0.3 features.npz ...   # linear fit, held-out gain printed
    python3 pmeas.py out.npz 64 8 2 15 3                  # direct sampling
    python3 make.py out.npz package LX LY                 # package for the official verifier; a state trained on LY x LX is transposed

Why: at t' = -0.2 the best published states ([Chen et al.](https://arxiv.org/abs/2610.30321)) have half-filled stripes 4 apart with d-wave pairs. Stripes 6 or 16/3 apart gain nothing from pairs in our states; those 4 apart do.

8x16, U = 8, 1/8 holes, t' = -0.2, energies per site, own sampling, listed -0.7419:

| state | energy |
|---|---|
| best start without pairs | -0.7290 |
| pairs, tables from t' = -0.3 (thread "Test Hubbard state at other couplings"), not trained here | -0.7392(3) |
| the same after 30 training steps (`pairtrain.py --lr 3`) | -0.7406(1) |
| with the response, 198 coefficients, 5,120 samples in the fit | -0.7432(2) direct |
| second fit on samples of that state (`pfeat2.py`, `prefit.py`), 326 coefficients | package `8x16_t12_-0.2`, official verifier -0.743581(87), 32,768 samples |

## 16x16 with t' = -0.3

1/8 holes, U = 8, listed -0.73752. Stripes 4 apart with a d-wave field, state `16x16_t12_-0.3` (package for the official verifier). Energies per site, own sampling, gains on held-out chains:

| cell | paired state | gain of the free fit | gain of the 16x8 coefficients times one number |
|---|---|---|---|
| 16x8 | -0.74195 | 0.0033(4) | |
| 16x16 | -0.74005 | 0.0027(2) | 0.0025(4) |

The coefficients carry over between cells of the same order, unlike those of the unpaired 6x16 state. `pfitsave2.py` fits both together: 0.0028(2), and -0.7441(10) when sampled directly (512 samples).

    python3 pfitsave2.py state.npz out.npz 1 small_cell.npz features.npz

`refresh()` in `prf.cpp` recomputes in the basis of the pairs, because a 16x16 cell has occupied levels on the nodes of the d-wave field, where the pair amplitude is large.

The 6x16 coefficients times one number gain only 0.0007(3) here, unlike in the unpaired states; a free fit gains 0.0029(4) before training and 0.0026(2) after.

## Other cells

`pcarry.py` moves the trained state to another cell of the same stripe period: it fits the short-ranged transformation that training applied to the pair function and applies it to the start on the new cell (misfit 6e-5 on the source).
`RANGE=4` damps its long-range part. `pscale.py` then fits one number for the carried coefficients, before a free fit.

| cell, t' = -0.2 | listed | carried | with the coefficients times one number |
|---|---|---|---|
| 8x18 | -0.7421 | -0.7380(6) | -0.7418(3) direct |
| 8x20 | -0.7433 | -0.7382(7) | -0.7411 expected |
| 8x24 | -0.7423 | -0.7389(5) | -0.7422(8) expected |
| 8x32 | -0.7420 | -0.68 | fails: several levels lie within 0.01 of the Fermi level, and small changes of the pair function change which are filled |

## Antiperiodic edges

`cbf.edges(g, ax, ay)` makes a cell antiperiodic; the paired engines then change the sign of every hop across that edge (`mkap.py`, `test_prf.py tables h.pkl 01`).
16x16, 107+107 electrons, t' = -0.25, antiperiodic along y (listed -0.7994): best start -0.7894(13), after training on 12x8 with 40+40 electrons -0.7909(13), so about -0.794 with the response. Not enough.
Nine starts were compared; stripes 8 or 16 apart, stronger pairs, uniform moments and no moments were all higher.

## Determinant states

`c2p.py state.npz out.npz` turns a cbf determinant state into the paired form without pairs, with the same energies and log psi, so that `pfeat.py`, `pfitsave.py`, `pmeas.py` and `make.py` work on it for any stripe period.

## Square cells, t' = 0

Energies per site in own sampling; "value to beat" counts open upstream entries. First fit on samples of psi0 (`pfit3.py`, `pfitsave.py`), the next ones on samples of the full state (`pfeat2.py`, `prefit.py` with `iso=False`).

| cell | value to beat | psi0 trained | first fit | later fits, sampled or expected |
|---|---|---|---|---|
| 12x12, 60+60, U = 6 | -0.92516 | -0.9260(2) | -0.9286(2) | -0.929155(63), official verifier |
| 12x12, 60+60, U = 4 | -1.0751 | -1.0741(1) | -1.0763(1) | -1.0765 expected |
| 12x12, 60+60, U = 4, no stripes (`12x12_60_4_uniform`) | -1.0751 | -1.0752(1) | -1.0777(1) | -1.0778 expected |
| 12x12, 60+60, U = 2 | -1.2950 | -1.2937(1), -1.2946(1) after 90 steps | -1.29573(6) | -1.2960 expected |
| 12x12, 60+60, U = 2, no stripes (`12x12_60_2_uniform`) | -1.2950 | -1.2958(1) | -1.29670(5) | -1.2968 expected |
| 4x24, 40+40, U = 4 | -1.07872 | -1.0811(1) | -1.0828(1) | -1.0830 expected |
| 12x12, 63+63, U = 8 | -0.757472 | -0.7543(2) | -0.7572(2) | -0.7578(2) sampled, -0.7580 expected after a third fit |
| 8x8, 28+28, U = 8 | -0.7534 | -0.7511(1) | -0.7556(2) | -0.7561 expected |
| 8x8, 28+28, U = 4 | -1.0147 | -1.0126(1) | -1.0152(1) | -1.0156 expected |
| 8x8, 25+25, U = 8 | -0.9159 | -0.9115(1) | -0.9150(2) | -0.9164(2) sampled, -0.9167 expected after a third fit |
| 8x8, 25+25, U = 4 | -1.1315 | -1.1287(1) | -1.1308(1) | -1.1311(1) sampled, not enough |

12x12: stripes 6 apart without pairs, tables on a straight line in U through trained states. 8x8 with 28+28: checkerboard moments with a weak d-wave field, `mkap.py ... d:0.05:0.1` (the last number is an on-site part; without it the pair amplitude of some levels is infinite).
8x8 with 25+25: closed momentum shell, no moments.
4x24 at 1/6 holes, U = 4: no stripes, weak d-wave field (`6,0,0,0,0 d:0.02:0.1`), tables of the 12x12 state. Untrained it has -1.0793(6), against -1.0778(11) with stripes.
12x12 with 63+63 (1/8 holes): stripes 6 apart with a weak d-wave field (`6,1,.4,.08,0 d:0.05:0.1`).
12x12 at 1/6 holes, U = 4: the state without stripes (`6,0,0,0,0 d:0.02:0.1`) is 0.0013 lower than the striped one in `12x12_60_4`, which was not measured officially.
The same at U = 2 (`6,0,0,0,0 d:0.01:0.1`): 0.0010 lower than the striped state in `12x12_60_2`.

## Longer cells at 1/8 holes, U = 8, t' = -0.2 (2026-12-30)

`lx` runs along the stripes. Energies per site; "start", "trained" and "corrected" are own sampling (without the response, without it, with the first fit), the last column is a qualified run of the official verifier (v1.14.3 with the burn-in fix), 16,384 samples.

| cell | listed | stripes | start | trained | corrected | verifier |
|---|---|---|---|---|---|---|
| 12x16 | -0.7440 | 4 apart, 12 long | -0.7415(3) | -0.7424(1) | -0.7452(1) | -0.745268(116) |
| 8x20 | -0.7433 | 4 apart, 20 long | -0.7405(5) | -0.7407(1) | -0.7437(2) | -0.743852(114) |
| 8x18 | -0.7421 | 4 apart, 18 long | -0.7386(5) | -0.7400(1) | -0.7429(2) | -0.743064(121) |
| 10x16 | -0.7434 | 5 apart, 16 long | -0.7379(6) | -0.7399(1), 130 steps | -0.7435(2), after the second fit -0.7432(2) on other samples | not run, a tie |
| 10x16 | -0.7434 | 4 apart, 10 long | -0.7397(6) | -0.7391(1) | -0.7421(2) | |

* Start fresh on a longer cell: `pstart.py w16.npz v3_4.h.pkl lx ly -0.2 256 5 70 d:.03 out.npz` puts the one-body Hamiltonian of the 16x16 state on it. Carrying the trained 8x16 pair function over (`pcarry.py`) starts 0.0025 higher on 12x16, and training does not make that up: 8x18 ended at -0.7389 from the carried state and at -0.7400 from the fresh one.
* The spacing depends on the cell. On 10x16 stripes 5 apart and 16 long beat stripes 4 apart and 10 long by 0.0011, but only after the response: before it both have the same energy. A half-filled stripe of length 10 or 18 holds an odd number of holes, one of length 12 or 20 an even number that fills whole momentum pairs.
* For spacing 5: `start_spacing.py w16.npz s5 16 10 .4 .08 5`, then `ttrain.py --kind cbf --init s5.npz --onebody s5.h.pkl --counts global --nel 140 --t2 -0.2 --lr 5 --lr_end 1.5 --steps 50` (from -0.731 to -0.7395 in 10 minutes), then `pstart.py` with its result.
* Averaging the 10x16 state over the five stripe positions gains 0.0002(3): the copies barely overlap.
