# Two-body response on paired Hubbard states

`psi(x) = J(x) Pf[R F R^T] (c0 + sum_k c_k f_k(x))`: the paired conditioned-backflow state of `X-hubbard-pairing-term` (`ppf.cpp`) times the two-body response of N-04, with the anomalous contractions that pairs bring.
Formulas at the top of `prf.cpp`. A move updates all local contractions by one small matrix, as in the determinant version.

Put these files next to `ppf.py`, `pstart.py` and the rest of `research/hubbard-backflow` on branch `claude/project-thread-oztfqa` (4edbd3b0), and `lfit.py`, `fit.py` of `research/hubbard-response` (0bc001e9) on the path. `bash build.sh hubbf pbf tbf cbf ppf prf`.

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
| the same with the response, 3,584 samples in the fit | -0.7426(8) direct, -0.7421(4) held out |

The 6x16 coefficients times one number gain only 0.0007(3) here, unlike in the unpaired states; the free fit gains 0.0029(4).

## 16x16 with t' = -0.3

1/8 holes, U = 8, listed -0.73752. Stripes 4 apart with a d-wave field, state `16x16_t12_-0.3` (package for the official verifier). Energies per site, own sampling, gains on held-out chains:

| cell | paired state | gain of the free fit | gain of the 16x8 coefficients times one number |
|---|---|---|---|
| 16x8 | -0.74195 | 0.0033(4) | |
| 16x16 | -0.74005 | 0.0027(2) | 0.0025(4) |

The coefficients carry over between cells of the same order, unlike those of the unpaired 6x16 state. `pfitsave2.py` fits both together: 0.0028(2), and -0.7441(10) when sampled directly (512 samples).

    python3 pfitsave2.py state.npz out.npz 1 small_cell.npz features.npz

`refresh()` in `prf.cpp` recomputes in the basis of the pairs, because a 16x16 cell has occupied levels on the nodes of the d-wave field, where the pair amplitude is large.
