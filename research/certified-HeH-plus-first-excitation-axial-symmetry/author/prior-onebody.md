# Certified continuum lower bounds of fixed-nuclei two-electron molecules

## Scope and outcome

This is a deterministic rational certificate, not an exact ground energy, variational upper bound, or claim of a literature record. Three actual QMBL instances from official repository commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16 are bundled unchanged with their license. All have one up and one down electron; the associated spatial sector is the full two-particle tensor product. The nuclei are fixed; the full continuum Coulomb Hamiltonian includes the nuclear repulsion.

| Instance | R Bohr | Previous total floor | New outward total floor |
|---|---:|---:|---:|
| Molecule/HHe-R1.4632_q1_s0_none | 1829/1250 | -4.036316651024605 | -3.369107317073 |
| Hchain/chain_2_O_R1.4_none | 7/5 | -1.785152857091206 | -1.435569536961 |
| Hchain/chain_2_O_R10_none | 10 | -1.190467375837903 | -1.017452070053 |

Registry physical per-electron normalization is half the total. Exact rational prior values, their immutable source links and all new selected fractions are in baseline.json and registry_rows.json. Source identity is checked by replay_spectral.py. Numerical optimization proposed trial coefficients and kernel parameters only; all conclusions are from selected rational witnesses.

## One-electron spectral count in prolate coordinates

Use xi=(rA+rB)/R>=1 and eta=(rA-rB)/R in [-1,1]; rA,B=R(xi±eta)/2. Relative to the midpoint, z=R xi eta/2 and transverse radius squared is R²(xi²-1)(1-eta²)/4. For h=-Delta/2-ZA/rA-ZB/rB, the physical volume measure is R³(xi²-eta²)/8. The sign of the form h-T equals the sign, up to positive constant, of the unweighted separable Sturm sum
* Ax=-d[(xi²-1)d]+p²xi²-R(ZA+ZB)xi;
* Ay=-d[(1-eta²)d]-p²eta²-R(ZB-ZA)eta;
* p²=-TR²/2.
Azimuthal m adds m²/(xi²-1)+m²/(1-eta²). This gives a negative-index bound, **not** equality of physical and unweighted Sturm eigenvalues.

Compact smooth tests away from the axis are H1-form dense: on bounded segments the logarithmic transverse cutoff costs O(1/log(1/epsilon)), and ordinary radial cutoffs handle infinity. Coulomb potentials are form-bounded by Hardy/Cauchy. A finite-dimensional physical negative subspace can be approximated in the form norm by these tests, preserving strict negativity, then mapped into the unweighted form. This suffices to bound physical spectral dimension by the unweighted negative index.

For coefficient a=xi²-1 or 1-eta², choose a positive g and L=g'/g. Q=sqrt(a)(d-L) gives A=Q*Q+B with B=V-a(L²+L')-a'L. Rational polynomial sign certificates prove B>=mu0. The factorization partner QQ*=-d(a d)+1/a+a(L²-L') admits positive test sqrt(a)g2; cancellation (a(d sqrt(a)))'/sqrt(a)=a''+1/a makes its Barta expression regular and certifies QQ*>=mu1>0. Hence Q*Q>=mu1 on the complement of its at most one-dimensional kernel. The m>=1 bounds similarly follow from positive sqrt(a)g2 tests for the m=1 operators and monotonicity in m².

These are form statements: close Q from compact tests. For Q*'s maximal distributional domain, w=sqrt(a)f has w' locally L² up to each finite endpoint because L is bounded there. Since w/sqrt(a) is L² and a vanishes linearly, its H1 trace must vanish. Cutting off at distance epsilon has squared graph error bounded by a constant times integral_0^{2epsilon}|w'|² ->0 using |w(x)|²<=x integral_0^x|w'|². At infinity use cutoffs on scale T; sqrt(a)=O(T), cutoff derivative O(1/T), and L² tails vanish. Thus compact tests are a graph core and the partner lower extends to the closed operator. The usual intertwining of positive spectra follows from polar decomposition of Q. No imposed physical Dirichlet surface or missing axial mode.

Radial tests g=exp(-p xi)(xi+1)^a exp(P(t)), t=(xi-1)/(xi+1), and angular exp(Q(eta)) have rational log derivatives. Multiplying radial inequalities by (1-t)^2 and compactifying angular eta=2t-1 gives polynomials. Complete interval Bernstein subdivision with nonnegative coefficients proves positivity. Generator and independent rational expansion replays are separate.

## Angular finite-tail Schur complement

Sharper one-body floor and rank proofs combine radial Barta lower mu_x with exact Legendre angular inertia. In unnormalized Legendre basis P_l of norm n_l=2/(2l+1), kinetic diagonal is l(l+1)n_l. Potential V=-p² eta²-d eta couples at most two degrees. Tail l>=L is bounded below by tail=L(L+1)-p²-|d|+mu_x>0 in L². Complete the square to lower the finite matrix by the exact cross correction sum_k V_ik V_jk/(n_k tail), with only k=L,L+1 coupled. Exact LDL pivots bound the negative index by the finite corrected matrix; parity blocks are used for symmetric nuclei. Independent replay uses direct Rodrigues polynomial integrals rather than the proposing recurrence. Positive centrifugal terms make the global floor valid for all m. Rank proofs combine radial excited complement, finite angular rank, and positive m1 form.

Selected exact one-body global floor / higher threshold / maximum rank:
* HeH+: -2.713753 / -1.395 / 1.
* H2 R=1.4: -1.2842693 / -.615 / 1.
* H2 R=10: -.60059 / -.3 / 2; odd m=0 floor -.59991.

Above floors/thresholds are not approximate eigensolver claims. Short rank-one trials below higher thresholds imply exactly one low spectral state. Long symmetric case even and odd m=0 trials below -.3 imply exactly two low states, one each parity.

## One-body trial moments and fidelity

Real rational trials chi=exp(-p(xi-1))P(xi-1)Q(eta) are in H1 form domain: the distance coordinates are Lipschitz, polynomial-exponential factors smooth away from nuclei, bounded gradients locally, exponential tails. Norm integral is integral (xi²-eta²)chi². Kinetic numerator is 2/R² times integral[(xi²-1)|d_x chi|²+(1-eta²)|d_y chi|²]; nuclear numerator is -2/R times integral[(ZA+ZB)xi+(ZB-ZA)eta]chi². Common factors cancel. All moments are exact factorial radial integrals and polynomial angular integrals. Independent replay uses the separated second derivative operator integrated against chi.

Given h>=h0+G(I-P) with G=h1-h0>0 and exact low projector P, trial overlap squared >=1-eps where eps=(E_chi-h0)/G. For rank-one product projector PP=P tensor P, its distance to trial product projector PPchi is <=sqrt(2eps-eps²)=D by rank-one projector identity. For long H2, calculate eps separately in even and odd sectors using their exact respective ground floors, and use maximum eps. Product decomposes into four orthogonal parity blocks; distance bound stays D. Independent replay validates exact inequalities and outward square roots.

## Positive bounded pair lower operator

For any nuclear center C, s=r1+r2, triangle implies 1/r12>=1/s. Midpoint distances also obey r_mid<=R xi/2, so 1/r12>=2/[R(xi1+xi2)]. Laplace 1/s=integral_0^infty exp(-ts)dt. On a finite interval width h midpoint m use nodes m±b h and weights h/2, b=288675/10^6. This is a lower quadrature: even-power series of cosh compare termwise since (2b)^2<=1/3 and 3^k>=2k+1. Discard positive tail. Convex mixtures over centers preserve the lower.

Sharpen nuclear-center kernel by K=r1 r2+vector_r1 dot vector_r2>=0, r12²=s²-2K. Bernoulli gives 1/r12>=1/s+K/s³ (collision via limiting inequality). For 1/s³=(1/2)integral t² exp(-ts)dt, use weighted Jensen on each [l,h], weight (h³-l³)/6 and node (3/4)(h⁴-l⁴)/(h³-l³); positive tail dropped. This produces a bounded nonnegative multiplication operator W<=1/r12, a finite sum of product features. Its orientation part uses r exp(-tr) and x,y,z exp(-tr); individual Cartesian products may be signed but their collective K factor is nonnegative. No neglect of signed terms in moments. Long H2 uses xi-only W, preserving each individual parity and allowing rank-four product projector.

The full two-electron Hamiltonian H>=2h0+ZA ZB/R+G(I-PP)+W. Replacing PP by PPchi costs at most GD in operator norm. Pchi compression of W has lower p, Qchi W Qchi>=0, cross-block norm squared <=c with c=||PPchi W² PPchi-(PPchi W PPchi)^2|| upper. Then G Qchi+W>=t where t=(G+p-sqrt((G-p)^2+4c))/2 by exact two-block Schur completion, t<=min(p,G). Hence selected total lower is 2h0+ZA ZB/R+max(0,t-GD). For rank-four product long H2, W and W² preserve individual parities, so minimum diagonal p and maximum variance c are valid. Using max with 0 independently follows from bare W>=0. No residual estimate on the real correlated molecular eigenfunction is assumed.

For trial products with W=sum w_i f_i(1) f_i(2), mean=sum w_i <f_i>² and second moment=sum_ij w_i w_j <f_i f_j>². Azimuth symmetry makes all transverse first and scalar-cross moments zero, x-y cross zero, and x²=y² mean follows R²(xi²-1)(1-eta²)/8. Signed scalar z moments use correct square enclosures.

All feature moments reduce to polynomial-weighted exp(-a xi-b eta), integrated exactly in radial coordinate and enclosed in angular coordinate. With X_i=integral_0^infty (1+y)^i P(y)^2 exp(-(2p+a)y)dy (rational factorial), Y_j=integral_-1^1 eta^j Q² exp(-b eta)deta, the normalized moment is exp(-a)(X_{i+2}Y_j-X_iY_{j+2})/Norm. Generator uses exact Taylor through degree 100 with absolute error bound and outward rational decimal intervals. Independent checker uses angular integration-by-parts recurrence at non-small b, and exact 150-term Taylor moment series when |b|<.1 to avoid ill-conditioned division recurrence. Both have explicit series remainders, no floating arithmetic relied on for bounds. Long H2 pariwise scalar moments are computed for each one-body trial.

## Reproduce from clean extraction

With Python standard library (proposal scripts may require SciPy, not needed for replays):
    sha256sum -c SHA256SUMS
    python replay_spectral.py
    python replay_projector.py
    python replay_orientation.py
    python finalize.py

Finalization reads only bundled baseline unless explicitly regenerating with --write. It selects the two orientation-corrected short candidates and the rank-four long candidate, applies exact outward rounding to 1e-12 total and verifies strict improvement over bundled prior floors.

## Negatives and performance caveats

Previous direct two-center cusp-residual integrations were not sufficiently tight (archived separately); this method avoids those difficult six-dimensional residual integrals. Within this packet, long_pair_screen.py tried a simple square-completion radial pair inequality (numerical estimate near -1.09839 total, not certified here), materially worse than selected rank-four projection. Long angular Barta tight thresholds failed until the finite Legendre tail Schur method improved them. Earlier gap/ground/projector certificates are retained as intermediate variants. replay_spectral.log records an older slow rational polynomial expansion, interrupted; the independent explicit transformed-polynomial implementation is replay_spectral_fast.log. replay_orientation.log records first independent orientation replay whose small-|b| angular recurrence became too wide (not an invalid generator claim); the final adaptive-stable replay is replay_orientation_final.log. No approximate-only bound is selected. Neither molecular variational upper nor literature-best claim is presented.

### Audit reproduction dependencies

The spectral checker requires SymPy; other exact arithmetic replays use Python standard-library fractions.
