# Geometry-resolved all-valence Coulomb density screening: rigorous molecular lower bounds

Three actual neutral all-electron continuum QMBL molecules, unchanged official source files from commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16, original license included. Latest baseline exact registry commit ee2c5e8fb6cc81777577eb507241999216e6e195, rows 5989–5991 (previous higher-shell projector bounds).

| Instance | Electron/spin counts | Previous certified total lower | New certified total lower |
|---|---:|---:|---:|
| C2-R2.34804_q0_s0_none | 12, 6+6 | -125.979968505047 | -112.536452525348 |
| N2-R2.07927_q0_s0_none | 14, 7+7 | -186.769892186579 | -166.220716838318 |
| O2-R2.28241_q0_s2_none | 16, 9+7 | -255.345607059280 | -230.154135555144 |

This independently replaces the previous lower argument: it includes **all** electron pair interactions in a density inequality and does not add any previous core-pair correction. These are rigorous continuum floors, not exact ground states, variational upper improvements, or phase/record claims. Exact fractions, normalization, prior source links and geometry are in registry_rows.json and baseline.json.

## Positive all-electron density inequality

For fixed nuclei separated by R, let xi_i=(r_iA+r_iB)/R≥1, eta_i=(r_iA−r_iB)/R. Midpoint distance ≤R xi_i/2 by triangle (the midpoint is average of two nuclear vectors). Thus
1/r_ij≥2/[R(xi_i+xi_j)]≥1/[R xi_i xi_j]
because xi_i+xi_j≤2 xi_i xi_j for both xi>=1. Define f_i=1/xi_i ∈(0,1]. Summing over every unordered pair once,
Σ_{i<j}1/r_ij≥[(Σ_i f_i)^2−Σ_i f_i²]/(2R)
≥ Σ_i(q f_i−f_i²/2)/R−q²/(2R),
by exact square completion (Σ_i f_i−q)^2≥0, any real q. Here choose integer q≥1 as screen-derived rational witness; no unknown valence orbital assumptions. The one-body potential U(ξ)=(q/ξ−1/(2ξ²))/R is positive and decreasing for q≥1, since derivative =(-q/ξ²+1/ξ³)/R≤0. Therefore U(ξ)≤U(1)=(q−1/2)/R. A simple separable pointwise lower:
(ξ²−η²)U(ξ)= [q ξ−1/2]/R−η² U(ξ)
≥ [q ξ−1/2−(q−1/2)η²]/R.
For ξ²−η²>0 define U_sep by dividing last expression by the positive Jacobian factor. Numerator is ≥(q−1/2)(1−η²) since ξ≥1; U_sep≥0 and ≤U, extends as bounded measurable potential at null-set nuclei. This is an exact operator/form lower, not an expectation approximation. No Coulomb pair omitted from sum and none counted a second time.

The full N-electron Hamiltonian satisfies
H ≥ Σ_i (h_phys(i)+U_sep(i)) + Z²/R−q²/(2R),
where h_phys=−Δ/2−Z/r_A−Z/r_B. Fixed spin antisymmetry remains on each component; this is not a trial Hartree-Fock upper or a claim that electrons are independent in true state.

## Exact dilation and modified separated Sturm spectra

As in previous certificates, exact one-body dilation x'=(Z/3)x makes scale s=(Z/3)^2, scaled centers charge 3 and separation R'=ZR/3, h_phys/s unitarily equivalent to charge3 ordinary one-body h. The added U_sep/s, multiplied by the prolate h−T positive Jacobian factor R'^2(ξ²−η²)/2, contributes exactly
R/2 [q ξ−1/2−(q−1/2)η²]
since R'^2/s=R². Note the physical R, not scaled R' in this contribution. Thus at negative scaled threshold T, p²=−T R'^2/2, separated forms are
A_m=−∂ξ[(ξ²−1)∂ξ]+p²ξ²−(6R'−Rq/2)ξ−R/4 + m²/(ξ²−1),
B_m=−∂η[(1−η²)∂η]−[p²+R(q−1/2)/2]η²+m²/(1−η²).
This exact change only modifies radial regular linear/constant potential and angular eta² coefficient; kinetic forms and domains unchanged. The same negative-index bound via unweighted prolate separation applies to the physical screened one-body operator: SPECTRAL_THEOREM.md derives form transformation, density of compact tests including axial log cutoffs. Since added U_sep bounded nonnegative, those form-domain arguments unchanged.

For radial count use recursive exact Sturm factorization as in prior higher shell archive, included here with full checker. On a=ξ²−1, radial operator -∂a∂+W+m²/a, positive test g=a^{m/2}exp(∫L) gives Q=√a(∂−g'/g), A=Q*Q+B with
B=W−a(L²+L')−(m+1)a'L−m(m+1).
Partner QQ* has same derivative and centrifugal (m+1)²/a with regular W_next=a(L²−L')+m a'L+m(m+1). Each residual μ_j exact lower from complete Bernstein positivity after compactification t=(ξ−1)/(ξ+1), rational log derivatives and outward coefficient selection. Polar decomposition and at most rank-one Q kernel yield λ_n(A_m)≥Σ_{j=0}^n μ_j by minmax. Each factorization compares true lower operator, not numerical Ritz. Degenerate endpoint domain details valid arbitrary m: w=√a f in Q* domain, e=−Q*f∈L², solve (g w)'=g e near y=ξ−1=0. Since g∼y^{m/2}, nonzero integration constant would yield f∼y^{−(m+1)/2} non-L². Thus |w(y)|²≤C y∫_0^y |e|², cutoff graph error vanishes. Infinity cutoff at scale T has √a=O(T), L² tails vanish; compact smooth core identifies partner Friedrichs extension. Confining p²ξ² tail and local weighted Rellich (y→sqrt y radial disk) give compact resolvent.

For each radial floor r_n, angular exact finite-tail Schur count via associated Legendre P_l^m of norm 2(l+m)!/[(2l+1)(l−m)!], kinetic l(l+1), eta² coupling l±2. Tail l≥L has floor L(L+1)−[p²+R(q−1/2)/2]+r_n>0. Exact LDL inertia of finite Schur lower counts negative angular modes. Independent checker derives associated Legendre moments directly from Rodrigues derivatives (not generator recurrence). Sum negative counts over radial n, stop at first zero count since actual radial eigenvalues ordered. m multiplicity 2 for m>0, stop all m at first m ground count zero by monotonicity of original radial/angular centrifugal forms. Therefore exact full one-body rank upper below each scaled T, with no omitted radial or azimuth sectors.

## Many-electron Pauli sum (no double counting)

We do not reuse previous core/pair lower except as comparator. Let increasing screened scaled thresholds T0,T1,... with rank count r0=0 and r_i upper at T_i. Functional calculus implies h_screened/s≥T0+Σ_{i≥1}(T_i−T_{i−1})(I−P_{<T_i}). In spin wedge^n, dΓ(P)≤min(n,r_i), so sum lower is nT0+Σ Δ_i max(n−r_i,0). Add both spin sectors (including O2 unequal 9+7), multiply by scale s and add constant Z²/R−q²/(2R). This is independent fresh density-screen lower. Selected thresholds:
* C2 q=8: rank0 −4.56, rank2 −1.39, rank3 −1.26, rank5 −1.25.
* N2 q=10: rank0 −4.52, rank2 −1.32, rank3 −1.22, rank4 −1.215, rank5 −1.213.
* O2 q=10: rank0 −4.57, rank2 −1.28, rank3 −1.24, rank5 −1.238.
All 13 selected rank certificates independently replay exact. Every lower endpoint rounded down to 1e−12 total.

## Numerical feasibility versus exact certificate; negatives

Numerical separated Ritz screen explores q integer 1..16 and estimates useful thresholds. Initial m>0 Gauss-Laguerre weight x^m underintegrated near-origin derivative/singular kinetic, so numbers in screen_original_quadrature.* were **not** variational/eigenvalue bounds and are retained only as a failed numerical proposal screen. Increasing quadrature order showed radial energy rising to exact Barta floor; corrected screen uses weight x^(m−1) with explicit extra x for m>0. These numerical energies are still estimates, not proof. Corrected screen C2 q8 ≈−112.297, N2 q8 ≈−165.550 (we selected q10, still material), O2 q10 ≈−229.170; exact lower results are independently verified and do not depend on these estimates. No precision claim for residual gap to actual interacting ground. Nonselected threshold counts and initial pilot attempts retained.

Requires Python standard library + SymPy for exact independent replayer; optional numerical proposing scripts need SciPy/NumPy. Replay:
    sha256sum -c SHA256SUMS
    python replay.py
The replayer verifies official source hashes and geometry/spins, exact dilation and q≥1, all selected radial factorization cells, associated-Legendre LDL counts, exact rank sum, nuclear/square-completion constant and strict gains over latest exact lower comparator. Generator outputs nonselected valid but weaker counts preserved. This packet does not require any previous bound for mathematical validity, only the baseline comparison.
