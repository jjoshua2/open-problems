# Contracted spherical finite-basis refinement
The proof in README.md applies to an uncontracted Cartesian superset. Here we
restrict to the benchmark's stated contracted spherical Gaussian basis, without
discarding any basis function. PySCF v2.15.0 mole.py make_bas_env multiplies
primitive coefficients by gto_norm(l,es); its radial normalization is proportional
to alpha^((2l+3)/4) at fixed l. Per-column overall scalar cancels in a span.
Source: https://github.com/pyscf/pyscf/blob/v2.15.0/pyscf/gto/mole.py
(functions gto_norm, make_bas_env, _nomalize_contracted_ao).
Each angular polynomial is rho^m r^(l-m) P_l^(m)(z/r), with +/-m
degeneracy. Rodrigues' formula gives rational coefficients in rho,z; all
powers represented exactly by the Cartesian primitive blocks. Contraction
matrix entries are exact rational products and interval fourth roots.
Independently enclose C^T S C, C^T A C before normalization and verify
congruence spectral bounds as in the original proof. The reference basis
literals and source SHA are pinned in basis_sources.json. The bound applies
only to this basis, not to a different basis or continuum.

Reproduce: OPENBLAS_NUM_THREADS=1 python contracted_chain.py cc-pvdz.dat 10 1.8 0 1/2
and with ALT=1, directed interval arithmetic. Numeric independent_contracted.py
uses a separate polynomial conversion (numpy Legendre derivatives), direct
Gauss-Hermite and adaptive Laplace integration, and generalized eigenvalues.
For H10 cc-pVDZ R=1.8, q=1, lambda=1/2 and mu=5/8, its unrounded numerical
diagnostic -0.7680402827390573 matches directed interval -0.7680406717238775;
fast conservative interval yields -0.7685442070835317. We register the weaker
common floor -0.768545. Do not confuse the arithmetic certificate with an
exact ground-state energy; residual short-range interaction was dropped.
