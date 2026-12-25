# Deterministic high-momentum cusp-tail feasibility pilot, finite N14 SC Gamma HEG rs=.8

The latest selected CI C25 exact trial E upper 1.0706120825 Hartree/electron is our predecessor. This pilot adds a finite contracted pair tail with Coulomb/kinetic-gap proxy, then optional bounded numerical refinement. New exact upper **1.0704144571**, interval [1.0704144570,1.0704144571] Ha/e. Improvement ≈197.625 µHa/e over old C25, still ≈1528 µHa/e worse than pending QMBL #338 1.0688865±.0000115 (warn/qualified one verifier seed). No stronger record claim/submission.

## Source and physics distinction
Reviewed Mark's pending #338, submission head e0e958e6a83e7f42604471b1eab79b7817086a3c; code pinned d9927d9dc12ebdfcc9641e33451fd595c547218d, `qmbl-heg3d-pair-amplitude/state.py` blob 2b057d95a1ab9300376c92f2381f60ab840399a3 and `research/gas-pair-amplitude/theory/derive.py` blob b951a57689e0c6e9e338cb18b3cfed7b7f313903. The actual state uses exponential pair and three-body Jastrow with contact slopes .25/.5, momentum-dependent backflow exponent, derivative pair terms and lifts. Ring-theory code fits constant/linear/quadratic pair amplitudes, diagonalizes a screened particle-hole kernel and uses analytic-contact-transform quadrature. The full exponent/backflow creates infinitely many many-body Fourier terms and its exact physical Hamiltonian expectation cannot be obtained by simply FFTing a one-pair function or by treating a transcorrelated non-Hermitian eigenvalue as a variational upper. A finite expansion of positive pair factors or truncated explicitly correlated geminal in a plane-wave determinant basis is legitimate after exact normalization/contraction; this pilot is that finite projected concept, simpler than the full contact-exact ansatz. It does not enforce an exact infinite cusp.

## Candidate generator
Reconstruct previous C25 base 51973 exact coefficient state with base.cpp and extra_expanded.txt, 7+7 spin zero total momentum. Preserve this state exactly. For top-magnitude parent determinants, remove occupied pair i<j, create a<b conserving momentum and spin with at least one outside |k|²≤25 and both inside new finite C. Candidate tail amplitudes accumulate minus parent amplitude times antisymmetrized Coulomb coefficient divided by positive integer kinetic excitation ΔT. This behaves q^-4 at high transfer, analogous to unlike-spin short-distance cusp Fourier tail. Round coefficients to integer. Rank by squared coefficient × kinetic excess (heuristic only). No missing contributions are treated as negative energy, and no extrapolation is certified. Contracted scalar α selected by numerical 2×2 generalized Rayleigh eigensolve, rounded to exact rational. For stratified controls, allocate 40k doubles and 60k higher-rank excitations and optimize separate scalars by 3×3 generalized eigensolve. Exact weights and energy recomputed from all retained determinants.

## Novel fast independent exact contraction
A valid determinant has 14 distinct sorted occupied spin-orbital indices; 7 of each spin and zero total momentum. Two distinct determinants can have a nonzero kinetic/Coulomb matrix element only if they differ by at most a pair. A single substitution is impossible in this fixed momentum/spin sector: same spin and total momentum imply same orbital. For each determinant, enumerate its 91 removed pairs i<j, and sort by the 12 common spectator orbital key. Two distinct states in a bucket share exactly 12 occupied orbitals (assert removed pairs disjoint), so their unique differing pair is represented once. No determinant pair elsewhere contributes, no duplicate unordered off-diagonal pair. Removal sign for sorted positions i,j (0-based) is (-1)^(i+j-1); product of two removal signs is the Slater-Condon sign for one pair substituted into the other. Antisymmetrized direct/exchange integer denominator s=|k-k'|², omitted zero transfer. Exact same-spin diagonal exchange and integer kinetic are accumulated. This computes the physical Hermitian finite Hamiltonian (not nonvariational transcorrelated). Integer trial coefficients bounded by 10^12; all signed 128-bit accumulator adds checked, products fit. Combined contractions use exact Python arbitrarily sized integer scaling with rational coefficients. Ewald normalization and rational interval are exactly that of previous independently audited SC C25 package, `cert_math.py`. Full base norm/T and all grouped Coulomb numerators match preceding exact C25 contraction bit-for-bit. Independent direct pairwise fermion annihilation/creation Python audit on 360 states matches every exact base/cross/tail integer, 232+772+3378 nonzero unordered terms. Full C100 151973 states, 13,829,543 keys (~498MB), exact contraction 5.4s, compared with old ~3min for 51,973 states. No full high-cutoff CI matrix allocated.

## Results (all rigorous outward upper endpoints)
| trial | determinants | upper Ha/e | gain vs prior C25 µHa/e |
|---|---:|---:|---:|
| C64 HF-only parent, 40k | 91973 | 1.0704536636 | 158.4189 |
| C64 24 correlated parents, 40k | 91973 | 1.0704536819 | 158.4006 |
| C100 48 correlated parents, 100k | 151973 | 1.0704149441 | 197.1384 |
| C100 stratified 40k doubles+60k higher, 2 scalars | 151973 | 1.0704530263 | 159.0562 |
| C100 100k + 16 matrix-free refinement steps | 151973 | **1.0704144571** | **197.6254** |

Selected high-amplitude unstratified tails consist entirely of doubles even from correlated parents. Forced higher-rank inclusion gives only 0.6703 µHa/e improvement on its own same-width doubles-only comparison. Numeric refinement with all coefficients unrestricted within the fixed C100 selected basis uses 16 diagonal-preconditioned residual directions, each a two-vector Rayleigh minimization, no matrix storage; ~24.3s, restricted numeric residual ~3.4e-9 Ha/e, gain only 0.487 µHa/e beyond single-scalar tail. Thus the dominant missing energy (~1.528 mHa/e versus pending pair-amplitude state) is not fixed by these high-momentum doubles; richer low/intermediate correlated configurations or analytically integrated pair-product ansatz needed. This is an evidence-based limitation, not proof about all cusp methods or all C100 determinants. At most one CPU, virtual memory cap 2.8 GiB. No GPU or external writes.

## Reproduce strongest proof
```sh
g++ -O3 -std=c++17 contract.cpp -o contract
gzip -dc trial_refined_C100.txt.gz >trial_refined_C100.txt
./contract 100 trial_refined_C100.txt
cp contract0.txt refined_rs0.8.txt
python cert_math.py refined_rs0.8.txt
```
State rows are integer coefficient for base component, coefficient for tail component, then 14 sorted orbit indices in the indicated cutoff basis. Final refined state uses only the base component for a direct exact contraction; the earlier controls use disjoint base+tail components. For control reproduction decompress each trial from its subdir; run `contract` at C64 or C100, or `contract_strat` at C100 for stratified. Call `optimize.py` or `optimize_strat.py` in package root, then `python cert_math.py combined_rs0.8.txt`. Scalar optimization may differ at roundoff but archived exact chosen scalar and combined contraction are available. Independently regenerate candidates:
```sh
gzip -dc coeff_exact_rs08.txt.gz >coeff_exact_rs08.txt
g++ -O3 -std=c++17 base.cpp -o base
./base 25 extra_expanded.txt coeff_exact_rs08.txt >base_C25.txt
g++ -O3 -std=c++17 tail.cpp -o tail
./tail 100 48 100000 >trial_C100.txt
g++ -O3 -std=c++17 refine.cpp -o refine
./refine 100 trial_C100.txt 16 0.03989191 0.03989191 >trial_refined_C100.txt
```
For independent subset audit decompress pilot48/trial_C100.txt.gz, compile contract and run `python audit_subset.py`; script creates a separate audit dir. No numerical Ritz residual is used as proof; frozen exact trial suffices.
