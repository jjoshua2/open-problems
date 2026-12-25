# Higher one-body orbital-shell counts tighten three existing continuum molecular proofs

This extends the rank-two occupied-core lower proof in immutable parent archive qmbl_heavy_diatom_core.tar.gz SHA256 81760ae640caf6e7641b9bfa1651fbd84db62206ac31db1a035658384915ed49. Its exact registry rows and original official QMBL files are bundled here. These are the same three actual fixed-nuclei continuum geometries, not new geometry/basis count padding.

| Instance | Prior total floor (parent proof) | Improved total floor |
|---|---:|---:|
| C2-R2.34804_q0_s0_none | -133.659968505047 | -125.979968505047 |
| N2-R2.07927_q0_s0_none | -201.796558853245 | -186.769892186579 |
| O2-R2.28241_q0_s2_none | -275.683384837057 | -255.345607059280 |

Additional gains 7.68, 15.026666666666, 20.337777777777 Ha total, respectively. Exact rows include thresholds/counts and physical per-electron normalization. All official source identities and exact geometry/spin counts are verified. The method gives rigorous lower bounds, not exact ground states, new variational upper estimates, phase identifications or literature best claims.

## Prolate one-body scaled coordinate

Reuse exact dilation h_Z,R=(Z/3)^2 h_3,R' up to unitary conjugation, R'=ZR/3, from parent proof. Physical pair and nuclear terms unchanged. SPECTRAL_THEOREM.md proves how a negative-index bound on the unweighted separable prolate Sturm form establishes the physical spectral count below T (not equality of physical operator and unweighted eigenvalues). For charges 3,3 in each azimuthal m sector (nonnegative integer magnitude), radial and angular forms are
A_m=-∂_xi[(xi²−1)∂_xi]+p²xi²−6R'xi+m²/(xi²−1),
B_m=-∂_eta[(1−eta²)∂_eta]−p²eta²+m²/(1−eta²),
p²=−T R'²/2. For m>0 multiplicity two (±m). All counts use actual full spectrum not imposed reflection parity on molecules.

## Recursive radial Sturm factorization, all eigenvalue indices

For a=xi²−1, general radial A_m=-∂a∂+W+m²/a, choose rational logarithmic trial L of exponential-polynomial factors, total positive g=a^{m/2}exp(∫L). Let Q=√a(∂−g'/g). Exact form identity
A_m=Q*Q+B, with
B=W−a(L²+L')−(m+1)a'L−m(m+1).
This follows because (a')²/4=a+1 and a''=2. Exact residual lower μ is certified by rational polynomial Bernstein subdivision of [0,1], t=(xi−1)/(xi+1), multiplied by (1−t)². Rational p slightly below sqrt(p²), rational coefficients, complete cell cover and nonnegative Bernstein coefficients. Tail behavior enforced in proposals to avoid near-infinity missed cells, but exact certificate covers whole compact interval.

Partner QQ* has form
−∂a∂ + W_next+(m+1)²/a,
W_next=a(L²−L')+m a' L+m(m+1).
Indeed QQ*=-∂a∂+a[(g'/g)²−(g'/g)']+(a')²/(4a)−a''/2, last correction =1/a. Substitution g'/g=L+m a'/(2a) gives displayed W_next. Repeat with m+1, fresh positive rational logarithmic trial, new exact residual floor μ_1, etc. At each step A≥μ+Q*Q, kernel of Q dimension≤1, positive spectra of Q*Q and QQ* agree by polar decomposition. Minmax now gives λ_n(A_m)≥μ_0+...+μ_n for n≥0 (index starts at zero): for n≥1, λ_n(Q*Q)≥λ_{n−1}(QQ*) because at most one zero state. No assumption of equal or approximate excited radial eigenfunctions. This count is also valid if kernel is absent, as allowing one extra zero state weakens the inequality.

Domains: use closed Q from compact smooth tests on xi>1, original radial Friedrichs form. Each partner W_next has confining quadratic asymptotic due L→−p; local regular portion bounded at xi=1, nonnegative centrifugal m²/a. Compactness of radial resolvent follows via confining tail and local weighted Rellich: near xi=1, coordinate sqrt(xi−1) identifies radial weighted energy equivalent to axisymmetric H1 on a disk; compact Rellich on bounded disk. To identify QQ* with the partner's Friedrichs extension, compact tests are a graph core for Q*: near y=xi−1=0, w=√a f, e=−Q*f∈L², w'+(g'/g)w=e. Here g~y^{m/2} times bounded positive smooth factor. Thus g w=C+∫_0^y g e, finite limit. If C nonzero, f~y^{−(m+1)/2} not L² (all m≥0), hence C=0. Cauchy gives |w(y)|²≤C' y∫_0^y |e|². Cutting off at epsilon therefore gives graph error tending to zero via epsilon derivative and this bound. At infinity scale-T cutoff with sqrt a=O(T) gives error vanishing with L² tail; interior smooth compact approximation standard. The argument repeats every chain step. No imposing artificial boundary at degenerating endpoint. The original physical form-density/log-axis cutoff argument is in SPECTRAL_THEOREM.md.

## Associated-Legendre angular Schur/inertia

B_m has associated Legendre basis P_l^m, l≥m, kinetic eigenvalues l(l+1), norm n_l=2(l+m)!/[(2l+1)(l−m)!]. Exact multiplication
eta P_l^m = (l−m+1)/(2l+1) P_{l+1}^m +(l+m)/(2l+1) P_{l−1}^m
with last absent at l=m. Therefore eta² couples |l−j|≤2. For any certified radial eigenvalue floor r_n, angular operator B_m+r_n has high-l tail l≥L bounded by tail=L(L+1)−p²+r_n>0. Lower finite Schur matrix in nonnormalized basis is diag l(l+1)n_l+r_n n_l plus potential matrix minus sum over last two boundary-coupled tail modes k=L,L+1 of V_ik V_jk/(n_k tail). Exact rational LDL inertia in each angular parity gives upper count of negative angular eigenvalues. Independent checker forms moments directly from derivatives of Rodrigues polynomial and integrates (1−eta²)^m exactly, instead of generator recurrence.

For fixed m, each radial n eigenvalue λ_n≥r_n, so count of negative pairs with angular eigenvalues is at most count(B_m+r_n<0). Stop radial sequence at first zero count because higher actual radial eigenvalues ordered. Sum m with multiplicity 1 for m=0 and 2 otherwise. Stop all m at first m channel with radial n=0 count zero, since original radial/angular forms monotone in m² (and domain no larger), so all higher |m| also nonnegative. This avoids any uncounted radial/azimuth tail. Each count yields a rigorous dimension upper for physical h<T via prolate form transformation.

## Additional shell sum and retaining the parent core/pair correction

Let physical parent rank-two threshold be t_0, parity core floors e_e,e_o, core projections P_e,P_o. New independently certified increasing thresholds t_i>t_0 have rank(P_{<t_i})≤r_i. Functional calculus gives the operator lower
h≥ t_K I − sum_i (t_i−t_{i−1}) P_{<t_i} − (t_0−e_e)P_e − (t_0−e_o)P_o.
For an eigenenergy in each interval this follows directly by the stepwise lower; below t_0 the two known core states are handled by their distinct lower floors. On spin wedge^n, Pauli gives dΓ(P_{<t_i})≤min(n,r_i) I. **Keep the parent missing-core penalty exactly** from the last two terms, rather than dropping it when applying shell count. Thus the revised one-body lower equals the previous base plus sum_i (t_i−t_{i−1}) max(n−r_i,0), plus the same missing-core penalty G_min(I−Π_full_core). The parent pair lower and projector-error argument therefore remain unchanged at the operator level, and adding the exact shell increments to its outward-rounded lower does not double count. Across both spins, increment is
sum_i (scaled T_i−scaled T_{i−1}) (Z/3)^2 [max(n_up−r_i,0)+max(n_dn−r_i,0)].
Even if rank2 increases, we conservatively retain the old G_min penalty/correction rather than claiming an extra benefit. All endpoints rounded down rationally.

Selected strongest nondominated useful rank thresholds (scaled charge3):
* C2: r=3 at −1.80, r=5 at −1.74.
* N2: r=3 at −1.78, r=5 at −1.74, r=6 at −1.72.
* O2: r=2 at −1.78, r=3 at −1.68, r=4 at −1.64, r=6 at −1.62, r=8 at −1.60.
Thresholds with count at least both spin counts contribute no gain and are not selected.

## Replay and negatives

Requires Python + SymPy; proposing optimization scripts additionally need SciPy/NumPy. Exact independent replay uses full logarithmic derivatives including singular centrifugal terms and symbolic cancellation, as opposed to generator's regularized polynomial formula. Angular replay uses direct associated-Legendre Rodrigues moments and independent LDL. All ten selected rank certificates (2+3+5) independently checked. Nonselected generator exact rows retained in ranks.json; they are not extra registry proofs. Full numerical screens are preserved: simple Laguerre radial comparison too loose; initial recursive trial constraints underresolved t almost 1 and failed exact Bernstein sign (failed_tail_constraints.log); corrected tail constraints and exact certificates succeeded. Other overly large thresholds/counts kept as negatives/nonselected. Parent immutable proof row and audit link are required for the underlying core/pair floor; this packet independently proves new rank increments, not a repeat of parent packet's feature replay.

    sha256sum -c SHA256SUMS
    python replay.py

All source metadata, exact scaled geometry, selected rank counts, shell increments and final exact rows checked.
