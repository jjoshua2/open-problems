# Data dictionary

All values come from this study except the instance names in hubbard_ids.txt, taken from [the pinned progress table](https://github.com/jjoshua2/open-problems/blob/5cb314bb45378fcdd15167c1c5ba1659658428b5/data/progress.csv). Use hopping t=1. Energy columns are **totals** unless the row below specifies per-site values. Lower is better. Subtract the numerical reference and divide by N to get error per site. No Monte Carlo standard errors apply.

| File | Unit and contents |
|---|---|
| data/numerical.csv | One row per graph and U. N sites, per_spin particles of each spin, exact is full-space numerical ED, ed_res and u2_res are vector residual norms. free_gap is the free last-occupied to first-empty difference. parent is a restricted Slater product times optimized exp(−gD). K1 to K6 count powers beyond the parent. Var columns are total variances. even_min and odd_min are fixed spin-exchange energy minima. parity_floor_per_site is the even-sector excess. |
| data/factors.csv | Three parents per case. U2 is an eigenvector at U=2, U2g has an extra positive optimized weight, SlaterG is the target-optimized parent. identity is the vector residual in the diagonal-change identity. F is the independently optimized switched factor trial. K2F adds this vector to K2. deltaF is its marginal per site. q and time are switching scale and fitted imaginary time. K2G adds a further scalar Gutzwiller trial, omitted when the exponent change is below 1e-6. parent_D is expected total double occupancy. |
| data/parity_checks.csv | Independent numerical representation. Spin-exchange parity ±1, energy and norm of residual for each of 330 solves. |
| data/predictions.csv | Test and train predictions after K2. err and pred_* are errors per site. reduced1 through reduced4 are total energies with the selected extra words. fit.json freezes the coefficients and greedy selection order. Feature order is in learn.py. |
| data/shell.csv | 63 open-shell cases. s prefixes denote simultaneous treatment of all tied products, c denotes a single linear combination selected before correction. s0/c0 are energies before correction. ndets counts full products, cdeg the dimension of a numerical tie at the contracted minimum. best_product columns search individual products separately, with their own scalar refit. even_Path and odd_Path use one combination per exchange parity and keep_both_Path takes the lower energy. |
| sector_certificate.json | Rational bounds and sign summaries from proof.py. The fractions for A_D and Z_D bound the one-sided expectations of total D. |
| sector_replay.csv | Real-space floating-point replay. ritz, hop2 and reference are totals, err_per_site is the Ritz error. hop2 is a separate two-hop trial repeated over step counts. |
| branches.csv | Plot data for the singlet A and triplet Z total energies. No interpolation is used to certify signs. |
| o39_comparison.csv | Two post-hoc comparisons. Energy columns are **per site**. The 4×3 5+5 row is outside the development and test sets. |
| amplitudes.csv | Synthetic real-matrix checks and median single-thread process microseconds. N is the determinant order. max_error is the maximum entrywise difference relative to the largest direct determinant magnitude in each test, then maximized over six draws. Timings vary. |
| screen.csv | Kinetic grid screen, inferred from ordinary square/rectangle identifiers. gap in units of t. products counts all up/down combinations in the partially filled shell. Excludes unsupported names. No interacting predictions. |

## Operator keys

* split1 contains I, D and T. split2 adds DD, DT, TD and TT. path1 splits T by the change in D. first_plus adds DD and D times each split hop. path2 adds all nine ordered pairs.
* split2_pm adds both single charge-changing hops to split2. split2_loop adds both creation/annihilation orders. pm_no_order also adds the two same-sign pairs. path2_noDD omits DD. end1 and end2 project every path onto each possible final D sector. Columns ending in rank count retained numerical directions.
* Stored energies have more digits than their evidence supports. Small differences below the stated comparison tolerances are ties. Rank thresholds, eigenvector choices in tied spaces, and finite precision can move last digits. Individual Slater products depend on the one-particle basis. The full shell at fixed g spans the same states under rotations of that basis.
