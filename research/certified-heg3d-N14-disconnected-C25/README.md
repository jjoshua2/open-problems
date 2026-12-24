# N14 simple-cubic HEG finite-C25 disconnected-selected CI pilot, rs=.8

This deterministic state improves the listed (accepted) VMC for HEG3D/sc_14_P_7_7_0.8 but does not improve the newer pending VMC #338. Do not submit as a competing stronger result. This is a method-specific proof-of-principle, not an exact ground state, continuum extrapolation or variational-energy record claim against all pending work.

Actual official live metadata read Dec24 UTC (blob SHAs in metadata.json), Gamma SC with 7+7 spins. Prior official VMC .8 = 14.99271382/14=1.07090813 Ha/e, sigma .0010536302/14=.0000752593. Two-SE gate 1.0707576114. Pending matching Mark-owned PRs #337 (.5, 3.4124385±.0000188), #338 (.8,1.0688865±.0000115), #339 (.9,.7736191±.0000110), #340 (1,.5686485±.0000079) are stronger, warn/qualified one-verifier-seed. Separate #204 at 1 gives .56868010±.0000251. No external writes.

## Fixed subspace and selection

Reconstruct earlier C25 cutoff, all 515 spatial orbitals, 1030 spin orbitals and 28,973 reference+CIS doubles at total momentum zero, plus prior 3000 selected triples/quads. Use exact previously audited finite Hamiltonian (see prior qmbl_cutoff_extension/frozen_C25_rs07/README.md), diagonal Ewald constant included. Solve density-specific .8 eigenvector on that basis (parent.log). Rank an extra 10,000 by squared approximate residual from the largest 200 parent amplitudes divided by integer kinetic excess, including excitations from previous higher-order parents. Rank additional 10,000 by a disconnected product proxy: choose pairs of the 1600 largest doubles whose four hole/particle orbital sets are disjoint, take maximum absolute product divided by reference coefficient, rank squared product times kinetic excess, excluding existing determinant and first selected set. Selection is heuristic and not a coupled-cluster calculation. It does not rely on signs/accuracy of product proxy for validity. Both expansions combined; their individual contribution is not isolated. 5,008,066 residual and 859,875 product candidates. Final basis 51,973 states, 12,250,551 nonzero symmetric entries.

Numerical Ritz (same expanded basis):
| rs | energy Ha/e | previous C25 | status |
|---|---:|---:|---|
| .5 | 3.4134501830514616 | 3.41390433777 | still loses |
| .8 | 1.0706120824484837 | 1.07141492969 | beats old listed 2SE, loses pending #338 |
| .9 | .7755674221077135 | .77646894279 | still loses |
| 1 | .5708385439524872 | .57182835493 | still loses |

The .8 exact integer-rounded trial vector scale 1e12 independently gives **[1.0706120824,1.0706120825] Ha/e**. Upper ceiling exact 428244833/400000000. Improvement over old listed center 0.0002960475 Ha/e = 3.934σ, over previous deterministic C25 Ritz 0.00080284719 Ha/e. Pending #338 is about 0.00172558 Ha/e better and likely far more effective from its cusp-explicit pair amplitude. This bound uses integer contraction and rational Ewald intervals, not the numerical Ritz residual as proof. Exact evaluator checked every spin population/total momentum, coefficient bounds, unique extras and overflow, evaluated 6,099,289 unordered off-diagonal terms. All four expanded numerical residuals ≤1.24e−10 Ha/e. Nonwinning densities are exploratory only.

## Reproduce
With exact archived selected basis, certified trial vector:
```sh
g++ -O3 -std=c++17 cert_cpp.cpp -o cert_cpp
gzip -dc coeff_exact_rs08.txt.gz >coeff_exact_rs08.txt
./cert_cpp 25 extra_expanded.txt coeff_exact_rs08.txt >contraction_rs0.8.txt
python cert_math.py contraction_rs0.8.txt
```
To regenerate candidate selection and Ritz in one CPU:
```sh
g++ -O3 -std=c++17 build.cpp -o build
g++ -O3 -std=c++17 rank.cpp -o rank
./build 25 extra_C25.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python solve.py . .8 parent
./rank 25 extra_C25.txt coeff_parent.txt 200 10000 10000 >extra_expanded.txt
./build 25 extra_expanded.txt
for rs in .5 .8 .9 1; do OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python solve.py . "$rs" "expanded_$rs"; done
```
For exact certification use archived frozen state even if numerical eigenvectors differ at roundoff. One CPU, virtual memory cap 2.8 GiB, ~13s ranking, ~169s expanded matrix, ~4s per density eigensolve, ~3min exact certification; pilot ~9min. No matrix binary archive required. Further higher cutoff and disconnected product corrections may improve deterministic basis results but expensive and not size extensive; no public submission recommended until surpassing stronger pending cusp-explicit results. High-value next theoretical direction analytically incorporating high-momentum cusp tail via explicitly correlated basis while retaining a rigorous variational contraction; no extrapolation as certified upper.
