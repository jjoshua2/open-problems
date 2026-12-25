# Certified continuum screening by variable-radius Coulomb shells

## Scope and scientific meaning

Fixed-nucleus, open-boundary, all-electron nonrelativistic atomic Hamiltonian in Hartree,
H=sum_i(-Delta_i/2-Z/|r_i|)+sum_{i<j}1/|r_i-r_j|.
We use the exact fixed N_up,N_dn fermionic sector of each QMBL input, not an approximate Thomas-Fermi energy, not a finite-basis Ritz energy interpreted as a lower bound. For molecules, an independent exact nonnegative weighted united-atom Hamiltonian identity transfers any atom bound with the same (Z,N,spin) to molecular total energy by addition of the certified nuclear repulsion. Here the stronger atomic lower bounds capture the screened one-particle density with rigorous continuum kinetic and Pauli corrections. No claim of matching the exact ground state or surpassing every literature lower bound. This is a constructive application of standard Onsager electrostatics and variational principles with a rational witness scheme. The Coulomb-positive smearing argument is related to Onsager's lemma (e.g. classical Coulomb gas smearing in Rougerie and Serfaty, arXiv:1307.2805) and the quantum screened-potential strategy of the molecular Scott-correction work arXiv:math-ph/0208044; we do NOT use asymptotic O-terms as finite-system bounds.

QMBL source commit: 8f93cdc52874c5da118c520485f6ce9b5d2eda16, path data/Atom/*.json; captured full official files and Git blob hashes included. Atom energy is total Hartree. Final values are outward exact fractions except diagnostic screen values. The checker binds actual Z,N,spin, model, boundary and no-basis convention to source; its hash manifest was collected from trusted GitHub files at the pinned commit. Offline replay recomputes each full blob hash but needs a trusted manifest/commit membership lookup to bind the official benchmark in an upstream verifier.

## 1. Electrostatic lower inequality (no density approximation)

Use Coulomb bilinear form D(mu,nu)=integral dmu(x)dnu(y)/|x-y| (no factor 1/2). For each fixed electron coordinate r_i != 0, let mu_i be the unit uniform spherical surface measure of radius a_i=alpha |r_i| around r_i, alpha>0. Newton's shell theorem gives potential 1/max(a,|r-centered_point|). One application to mu_i and then another to mu_j gives D(mu_i,mu_j)<=1/|r_i-r_j| for i!=j, independently of radii. Self-energy D(mu_i,mu_i)=1/a_i; shell surface measures have finite Coulomb energy. For signed finite-energy measure eta, D(eta,eta)>=0 (Fourier kernel 4 pi/|k|^2, or integration by parts of electric field energy; approximating the finite-energy shell distributions by smooth densities makes this rigorous). Let nu be a positive sum of concentric origin shell charges q_j>=0 at radii b_j>0. No neutrality assumption is needed. Expanding D(sum mu_i-nu,sum mu_i-nu)>=0 yields

sum_{i<j}1/|r_i-r_j| >= sum_i[D(mu_i,nu)-1/(2 alpha |r_i|)]-D(nu,nu)/2.

This is a pointwise configuration inequality, hence a quadratic-form operator lower bound on the standard Coulomb form domain (collision sets measure zero). It preserves the many-electron exchange symmetry since the same one-body inequality applies to each electron.

Set Z_e=Z+1/(2 alpha); change radial units x=Z_e r; rescale reference shell radii to b_j=Z_e b_j^physical. Then

H >= Z_e^2 sum_i [-Delta_{x_i}/2-1/|x_i|+V(|x_i|)] - Z_e^2 C,

where V(x)=sum_j q_j f(x,b_j,alpha)/Z_e, C=sum_{j,k} q_j q_k/(2 Z_e max(b_j,b_k)). For a uniformly distributed point on the electron shell, its distance s to origin has density s/(2 alpha x^2) on [A,B]=[|1-alpha|x,(1+alpha)x]. Hence f=E[1/max(s,b)].
For x=0, f=1/b. For b>=B, f=1/b; b<=A, f=1/(max(1,alpha)x); otherwise f=(B-b/2-A^2/(2b))/(2 alpha x^2). Both implementations evaluate this rational expression, but the independent checker separately integrates s/max(s,b) by splitting the interval at b. Monotonicity globally: write s=x|e+alpha omega| with fixed polar unit e and uniform omega independent of x. Each integrand 1/max(x|e+alpha omega|,b) is nonincreasing in x. Therefore V is nonnegative and nonincreasing, including branch transitions, and V(right endpoint) is a valid pointwise lower step on each radial cell. No interpolation or sample-grid assumption.

## 2. Radial continuum lower spectral certificate

The one-electron central-potential operator decomposes into radial channels l=0,1,... with multiplicity 2l+1, acting on u(r)=r R(r) in L2(0,infty), u(0)=0, in scaled x coordinate:
h_l=-1/2 d²/dx²+l(l+1)/(2x²)-1/x+V(x).
Standard form domain: H^1_0(0,infty), with centrifugal term for l>0; all inequalities below hold on smooth compactly supported radial functions with zero boundary trace and extend to the closed form. Coulomb singular term is form-bounded by kinetic. Reference C constant is kept exact. For l fixed, to certify j-th eigenvalue (zero-indexed) >= lambda, bound maximum dimension of a subspace on which q_l-lambda||u||² is strictly negative by j (min-max). lambda is nonpositive. If lambda is the bare hydrogenic endpoint -1/[2(l+j+1)^2], valid directly because V>=0.

For improved lambda, cut at R with R|1-alpha|>=max b_j (we use alpha!=1). Then f=1/(max(1,alpha)x) for x>=R, so exact tail effective potential is l(l+1)/(2x²)-g/x where g=1-sum q_j/[max(1,alpha)Z_e]. Its minimum on [R,infty) is min of zero, value at R, and stationary value -g²/[2l(l+1)] if g>0,l>0 and l(l+1)/g>=R. Ignoring centrifugal term gives common (l=0) tail lower. Require lambda<=common tail lower. Tail kinetic form nonnegative; discard its whole contribution to q-lambda, without imposing Dirichlet boundary at R. Equivalently relax to a Neumann cut: no surface derivative penalty or approximation. Nodal values at R remain free.

On every finite cell [a,b] with a>0, h=b-a, define p=min_{x in [a,b]}[l(l+1)/(2x²)-1/x]+V(b)-lambda. The min is attained at endpoint or x=l(l+1) if within cell; all values rational. Decompose true continuous u on [a,b] into its linear interpolant from endpoint values L and residual w with zero endpoint trace. Exactly integral L' conjugate(w')=0. The lower form on this cell is

1/2||L'||²+p||L||²+1/2||w'||²+p||w||²+2p Re<L,w>.

Dirichlet Poincare ||w'||²>=pi²/h² ||w||²>=(9/h²)||w||² (pi>3), so k=9/(2h²)+p must be >0, verified rationally. Square completion in Hilbert space yields residual + cross term >= -p²||L||²/k. Resulting lower matrix in nodal variables (L(a),L(b)) is

(1/2h)[[1,-1],[-1,1]] + (p-p²/k)(h/6)[[2,1],[1,2]].

Every cell retained; no assumed finite-dimensional approximation. Omitted residual directions bounded by completion of squares. This is the quadratic-form Schur argument, not merely Ritz.

### Singular first interval [0,h]

Here u(0)=0 and u=L+w, L(x)=v x/h, v=u(h), w(0)=w(h)=0. Discard V>=0, centrifugal term>=0 and -lambda>=0. Exactly ||L'||²=|v|²/h, and integral |L|²/x=|v|²/2. Cross kinetic integrates to zero. Cauchy from w(x)=integral_0^x w' gives |w(x)|²<=x integral_0^x |w'|², hence integral_0^h |w|²/x <= h||w'||². Moreover |integral conjugate(L)w/x|<=|v|/h sqrt(h)||w||<=|v|sqrt(h)||w'||/3 by same Dirichlet Poincare inequality. Thus first-cell form >= |v|²(1/2h-1/2)+(1/2-h)||w'||²-2|v|sqrt(h)||w'||/3. Since h<1/2 (fixed h=1/200), complete scalar square, obtaining first nodal diagonal

d_0=1/(2h)-1/2-h/[9(1/2-h)].

No evaluation of Coulomb at singular endpoint.

### Negative index and missing levels

Assemble real symmetric tridiagonal nodal matrix M of finite cells. We have proved full radial form q_l(u)-lambda||u||²>=y*My, where y is vector of nodal values. On any strictly negative subspace, trace map to y is injective (nonzero u with y=0 would have nonnegative q) and its image is strictly negative subspace for M. Therefore negative dimension of full continuum radial form <=negative inertia(M). Primary checker rounds M down in Loewner order: floor every entry after scaling by 10^12, then subtract one extra integer on each diagonal for every adjoining off-diagonal. Remainder symmetric diagonally dominant with nonnegative diagonal, hence positive semidefinite. Exact integer determinant recurrence counts negative pivots from leading-minor sign changes (all nonzero required). Independent verifier instead uses unrounded rational matrix, independently assembled from gradient and mass forms, and encloses signs of LDL pivots with outward rational fixed-point intervals (2^-100); no determinant recurrence or generator import. A pivot whose interval contains zero is rejected.

For l<4 certify j=0,...,4-l: last endpoint j=4-l is lower floor on all later radial modes; saved one-electron explicitly enumerated modes j=0,...,3-l. For l>=4, pointwise lower bound of effective potential at l=4 also bounds all higher angular momentum potentials by centrifugal monotonicity. On first small cell l(l+1)/(2x²)-1/x>=0; on each other cell use rational min above plus V(right); tail uses exact tail min. Kinetic nonnegative. Thus high angular modes have rigorous common floor. Take min over all omitted-mode floors (including continuum), append N copies conservatively before sorting orbital energies. Sum N_up and N_dn lowest covered one-electron floors separately, after multiplying each radial mode by its angular degeneracy 2l+1. Pauli exclusion in each spin sector plus min-max gives lower many-electron spectral sum; appending N fictitious floor entries can only make it weaker, not unsafe. No finite-volume, basis-completeness, or missing-tail assumption.

## 3. Replay

Run "python verify_shell.py certificate_18.json certificate_30.json" to execute two initial pilot certificates, with no third-party modules beyond Python standard library. Proposal generator uses SciPy/NumPy and is not required for verification. shell_screen.py optimizes shell charges by approximate eigenvalues (diagnostic only), fem_cert.py proposes lower endpoints numerically then certifies all nontrivial inequalities by exact integer recurrences. verify_shell.py independently reconstructs and checks from witnesses, rejecting unsupported/invalid sectors or uncertain pivots. "python verify_shell.py" verifies all extra certificates under certs/ if included.

Pilot results (total Ha):
- Atom/Ar_q0_s0_none: -575.9969931992093 vs registry -615.7983518051852, +39.80135860598 Ha.
- Atom/Zn_q0_s0_none: -1901.9188100999122 vs registry -2094.277893996278, +192.35908389637 Ha.
Both source JSON hashes checked against official pinned files; 28 independent radial exact inertia checks passed. These are much stronger lower bounds but not predictions of actual energy.

## 4. Full sweep and independent replays

The finer grid (ratio 201/200) and screened-shell proposal sweep produces 46 independent exact sector witnesses. The independent unrounded interval-LDL replay passed all 46 and all 644 nontrivial radial index checks. The 33 official atom files all match pinned Git hashes and metadata. 22 of 33 official atoms improve the then-current registry (1,434 distinct instances, old registry blob c1b181a15d23f77b01de83a3643c873f6ddd7297); 11 lighter cases did not improve and are retained in atomic_excluded.json. Ar gains 45.2642 Hartree; Zn gains 203.3446 Hartree. The entire atom comparison and exact totals are in atomic_results.json and comparison_registry.csv.

Molecular transfer of the screened atomic witnesses in the correct fixed spin sectors uses the previously audited convex united-atom quadratic-form identity. Nuclear repulsion is bounded outward via exact integer inverse-distance floors at scale 10^12. Independently recompute each full official molecule Git blob, all 1,842 nuclear pair endpoints by integer binary search and exact total/per-electron normalization (254 molecule instances tested). Against the registry snapshot alone, 99 improve; after including stronger concurrent interacting IMS candidates (source-matched exact totals captured in interacting_ims_frontier.json), 30 improve and 224 do not. Only those 30 are in molecular_results.json; prior intermediate 99-win list preserved separately. We must not submit competing weaker certificates. To replay atom and transfer independently, run "python verify_shell.py" then "python verify_transfer.py --skip-atomic" (the second checks all exact nuclear terms and comparisons; the first rechecks all atomic witnesses). Alternatively "python verify_transfer.py" separately replays every used atom witness. Both use Python standard library only. The "atomic_results.json" and "molecular_results.json" exact fractions are ready for registry comparison and archival. This package contains the original pilot and diagnostic failures, not only successes. For verifier use, supported angular cutoff is explicitly fixed at l=4.
