# Zero-refit transfer of continuum dipole-dispersion CI, N=6 R=10

Certified total upper **−3.00002861573 Ha** (−0.50000476928833 Ha per atom). Actual QMBL Hchain/chain_6_O_R10_none, six electrons, Nup=Ndn=3, open 10 Bohr spacing, continuum. Official FermiNet −2.999946±.000012; matching pending Muse #174 plain 1s −2.99999154±.00001224 total. Upper lower by 37.07573 µHa, 3.03 times pending reported SE. Comparison only against central estimates, not proof exact pending state above. Fixed-state trial interval width 1.82e−10 Ha. Same source pin and current default blob 17d969960c2c1ba1b46b33ad2ebf593bf2e8839f. Sector populations fixed; total-spin eigenstate not asserted or required. Not exact ground or ground lower.

## State and transfer
Identical atomic s contraction (16 exact-decimal Gaussian primitives, normalized analytically) and p exponent as N4 dispersion proof, no refitting or optimizing on this size. Ground determinant occupies alternating sites up/down, plus 15 determinants exciting both neighbors of each adjacent pair to same x/y/z p orbital. Exact decimal amplitudes 1, then −.001026, −.001026, +.002053 per pair, rounded from original N4 opt. Independent numerical refit saved solely as diagnostic, gives −3.0000286158295 vs frozen near-identical. Source basis none; actual trial finite span in continuum. This is correlated state beyond Muse's plain 1s determinant.

## Proof and scaling
All full analytic Gaussian contractions as N4 proof, no screening or spatial truncation. Main difference: generalized Slater matrix from per-spin overlap minors instead of joint spin-permutation enumeration. Define C_ij=(-1)^(i+j)det S deleting row i and column j; C_ik,jl=(-1)^(i+k+j+l)det S deleting sorted row pair i<k and column pair j<l. For each spin block, overlap D=det S; Hblock = sum C_ij h_ij + sum_{i<k,j<l} C_ik,jl [(ij|kl)−(il|kj)], with chemists integrals over bra/ket occupied orbitals. Exact determinant expansion of each tiny minor with fermionic sign, no inverse. Full many-electron H=H_up D_down+D_up H_down+sum C^up_ij C^down_kl (ij|kl)+E_nuc D_up D_down. Gram D_up D_down. This follows by grouping the ordered Slater permutation matrix element by one/two acted coordinates. N4 independent full direct permutation calibration matches within 8.9e−16 overlap/5.3e−14 numerical H (calibration4 archive). The primitive Gaussian interval paths use differential Hermite+Laplacian or alternative combinatorial Hermite+gradient and higher-Boys recurrence, exact all matrix entries and directed tails. Exact Fraction checker verifies symmetric matrices, intersecting enclosures, positive norm and outward rounded common bound; numerical eigenproposal not relied upon.

Reproduce:
    OPENBLAS_NUM_THREADS=1 python corr.py 10 6
    OPENBLAS_NUM_THREADS=1 ALT=1 python corr.py 10 6
    python verify.py 6

Original runs 138s/97s with shared CPU, no GPU. Source license SHA from exact pinned QMBL copy. Primary and alternate exact matrices and fixed coefficients saved. N4 prior trial separately archived; N8/N10 same transfer being tested, not counted here. Optional NUMERIC=1 screens/optimal coefficients retained to demonstrate absence of meaningful refit gain. 
