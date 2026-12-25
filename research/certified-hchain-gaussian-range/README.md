# Range separated certified hydrogen-chain lower bounds
All energies in Hartree per atom, neutral H chains, open geometry, fixed nuclei,
balanced spin. These are lower bounds, not trial-state energies or exact ground
states. Finite-basis results cannot be extended to the basis-free problem.
The PySCF basis source literals in basis_sources.json are pinned by upstream
blob SHA and include every hydrogen primitive. The uncontracted full Cartesian
primitive span contains the contracted spherical basis and is therefore a safe
relaxation for a lower bound.

Let v_mu(r)=erf(mu*r)/r, a positive-definite kernel (Fourier multiplier
4*pi*exp(-k^2/(4*mu^2))/k^2), pointwise no larger than 1/r. Let eta be q
times a centered normalized Gaussian at each nucleus; identity
0 <= <rho-eta,v_mu*(rho-eta)> for the electron point-charge measure rho
gives sum_{i<j} v_mu(rij) >= sum_i (v_mu*eta)(ri)
- N v_mu(0)/2 - <eta,v_mu*eta>/2.
For eta width nu, write lambda=mu*nu/sqrt(mu^2+nu^2), and
lambda2=1/sqrt(2/lambda^2-1/mu^2). Point-reference limit nu=infinity
is allowed. Dropping 1/r-v_mu pair repulsion leaves independent one-body
operators T - sum_A [1/r_A - q erf(lambda*r_A)/r_A] and constant
C=E_nuc - N*mu/sqrt(pi) - q^2*N*lambda2/sqrt(pi)
- q^2*sum_{A<B} erf(lambda2*R_AB)/R_AB.
For fixed equal spin occupations, fill the lowest N/2 spatial eigenvalues twice.
No unknown charge density or assumption of self-consistency enters the inequality.

Axial symmetry: rho^(m+2k)*(z-Z_A)^j*exp(-alpha*r_A^2)*exp(i*m*phi),
m+2k+j=l, spans every full Cartesian shell after pairing +/-m. Integrate
rho using factorial gamma moments, z via Gaussian polynomial moments.
Point-charge nuclear terms use the Laplace integral with transformation
h=t/sqrt(p+t^2). The short attraction uses moments F_j(p*d^2) minus
h0^(2j+1)*F_j(p*d^2*h0^2), h0=lambda/sqrt(p+lambda^2).
Common factor sqrt(pi) in S,T,V cancels. No angular sectors are removed.
Overlap diagonal normalization uses intervals. Approximate eigensolver X is only
a proposed congruence, never trusted: enclose X^T S X-I and X^T A X-diag(ev),
bound their spectral norms by absolute row sums. With eS<1, X is invertible;
the min-max theorem gives ordered eigenvalue lower bounds, dividing by
1-eS for negative and 1+eS for nonnegative diagonal lower endpoints.

Reproduce with OPENBLAS_NUM_THREADS=1 python extended_chain.py cc-pvdz.dat 10 1.8 0 1/2
and ALT=1 OPENBLAS_NUM_THREADS=1 python extended_chain.py cc-pvdz.dat 10 1.8 0 1/2.
ALT uses direct directed elementary interval series and analytic tails rather than
the conservative fast-series margins. The separate independent_numeric.py
uses Gauss-Hermite and adaptive numerical Laplace integration (diagnostic only,
not certification). It agrees on the unrounded H10 cc-pVDZ value -0.76900074955,
with primary lower -0.76995639601 and alternate lower -0.76900148009. Use
the weaker common floor -0.769957. Prior continuum floor was -1.175278.
This closes about 66% of the interval to the listed energy near -0.564.
High-basis and dense-cell ill-conditioning may prevent a useful certificate;
no null or failed result is registered.
