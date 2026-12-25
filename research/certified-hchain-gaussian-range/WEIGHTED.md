# Weighted rowwise interval certificate for dense basis
For every positive vector w and symmetric residual E, the inequality
2|x_i x_j| <= (w_j/w_i)|x_i|²+(w_i/w_j)|x_j|² proves
-diag(r_i) <= E <= diag(r_i), r_i=sum_j |E_ij|w_j/w_i.
It is the rowwise proof in ROWWISE.md with arbitrary verified positive weights.
The numerical Perron vector and numerical solutions of
(diag(target)-abs(E))w=1 merely propose such weights. Never trust the solve:
each chosen vector is strictly positive and every ratio/sum is enclosed in
longdouble interval arithmetic. Require all overlap residual rows <1.
Exact generalized min-max then lower-bounds all ordered eigenvalues.

H30 cc-pVDZ R1: unweighted longdouble failed for the useful lambda=1/2.
Simple Perron weighting passed at -0.8410363519. Choosing separate candidate
weight vectors to protect the occupied low-spectrum rows, from constrained
diagonal targets, improved the floor to -0.7536242336377887. Independent
Gaussian-Hermite/Laplace diagnostic -0.753595486325192 agrees to 29 microHa/atom.
All directions are retained. The default proof inputs are exact decimal
basis exponents and contraction coefficients pinned in basis_sources.json.
Exact Machin pi and wide endpoint arithmetic discussed in WIDE.md.

Reproduce: OPENBLAS_NUM_THREADS=1 python constrained_wide_chain.py cc-pvdz.dat 30 1 0 1/2.
This runs the checked spectral inequalities, not a floating point energy claim.
