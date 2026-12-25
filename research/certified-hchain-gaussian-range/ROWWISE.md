# Rowwise spectral enclosures
The old congruence proof took a maximum error over all eigenvectors, sometimes
dominated by badly conditioned high-energy orbitals. In rowwise_chain.py,
let X be any invertible numerical candidate, represented by exact binary64
entries. Enclose B=X^T A X and M=X^T S X, where S is the positive overlap.
For a symmetric residual E, |u^T E u| <= sum_i r_i |u_i|^2, r_i=sum_j |E_ij|
by 2|u_i u_j| <= |u_i|²+|u_j|². Thus
diag(e_i-rB_i) <= B and diag(1-rS_i) <= M <= diag(1+rS_i).
All rS_i<1 guarantees that X is invertible and M is positive definite.
For each coordinate let a_i=e_i-rB_i and b_i=a_i/(1-rS_i) if a_i<0,
a_i/(1+rS_i) otherwise. For any real threshold t, on the coordinate span
of indices b_i>=t, B-tM is PSD: use the lower bound for M if t<0,
upper if t>=0. The generalized min-max principle shows that the sorted
b_i lower-bound all ordered eigenvalues. No directions are dropped.
All row sums, arithmetic and division are outward-enclosed, and the
candidate eigensolver is never used as proof.

The 30-site triple-zeta case previously had a very pessimistic uniform
roundoff floor -1.160326; using individual row errors, the fast certificate
is -0.7743302417, in agreement with directed interval -0.7734644810 and
independent numerical integration -0.7732084512. The 10-site dense case
improves from -0.756873 to -0.7519260806, independently integrated
-0.7519154317. The 50-site DZ case improves further by the same principle.

Five-zeta H10 R1.8: directed contracted interval certificate -0.7708921252,
independently integrated -0.7704123705. This documents finite basis only.
Use strict outward rounding of all reported lower floors.
