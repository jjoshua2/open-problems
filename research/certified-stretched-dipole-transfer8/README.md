# Zero-refit transfer of continuum dipole-dispersion CI, N=8 R=10

Certified total upper **-4.00004009076 Ha**. Actual QMBL Hchain/chain_8_O_R10_none, eight electrons Nup=Ndn=4, 10 Bohr, open. Official point -3.99988±2.4e-05; pending #172 -4.00000104±1.48e-05. Lower than pending central by 39.05076 µHa (2.639 reported SE); exact fixed-state interval width 3.13e-10 Ha. Fixed spin populations, not exact total-spin assertion or exact ground state. Current/pin unchanged official blob 7ffaede6bbfa1d8156358d31de863141ff68b5db. No optimization on N8.

## State and transfer
Identical atomic s contraction (16 exact-decimal Gaussian primitives, normalized analytically) and p exponent as N4 dispersion proof, no refitting or optimizing on this size. Ground determinant occupies alternating sites up/down, plus 21 determinants exciting both neighbors of each adjacent pair to same x/y/z p orbital. Exact decimal amplitudes 1, then −.001026, −.001026, +.002053 per pair, rounded from original N4 opt. Independent numerical refit saved solely as diagnostic, gives nearly identical energy to frozen trial (see screen10.log). Source basis none; actual trial finite span in continuum. This is correlated state beyond Muse's plain 1s determinant.

## Proof and scaling
All full analytic Gaussian contractions as N4 proof, no screening or spatial truncation. Main difference: generalized Slater matrix from per-spin overlap minors instead of joint spin-permutation enumeration. Define C_ij=(-1)^(i+j)det S deleting row i and column j; C_ik,jl=(-1)^(i+k+j+l)det S deleting sorted row pair i<k and column pair j<l. For each spin block, overlap D=det S; Hblock = sum C_ij h_ij + sum_{i<k,j<l} C_ik,jl [(ij|kl)−(il|kj)], with chemists integrals over bra/ket occupied orbitals. Exact determinant expansion of each tiny minor with fermionic sign, no inverse. Full many-electron H=H_up D_down+D_up H_down+sum C^up_ij C^down_kl (ij|kl)+E_nuc D_up D_down. Gram D_up D_down. This follows by grouping the ordered Slater permutation matrix element by one/two acted coordinates. N4 independent full direct permutation calibration matches within 8.9e−16 overlap/5.3e−14 numerical H (separate N6 archive calibration4). The primitive Gaussian interval paths use differential Hermite+Laplacian or alternative combinatorial Hermite+gradient and higher-Boys recurrence, exact all matrix entries and directed tails. Exact Fraction checker verifies symmetric matrices, intersecting enclosures, positive norm and outward rounded common bound; numerical eigenproposal not relied upon.

Reproduce:
    OPENBLAS_NUM_THREADS=1 python corr.py 10 8
    OPENBLAS_NUM_THREADS=1 ALT=1 python corr.py 10 8
    python verify.py 8

Original proof logs include shared CPU timings, no GPU. Source license SHA from exact pinned QMBL copy. Primary and alternate exact matrices and fixed coefficients saved. N4 prior trial and N6 transfer separately archived. Optional NUMERIC=1 screens/optimal coefficients retained to demonstrate absence of meaningful refit gain. 
