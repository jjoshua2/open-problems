# Positive geometric density-feature lower: aggregate three representative continuum molecules

Three actual neutral all-electron continuum QMBL molecules, original source files from pinned commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and Apache license bundled. Comparison to latest independently replayed all-valence density proof (parent archive qmbl_density_screen_certified.tar.gz SHA256 7cf24510cad13665e215c42e35a7ab1078a3c41874526c1045aa8816c732429b, exact rows bundled in parent_density_rows.json). O2 pilot was frozen separately before transfer, immutable SHA256 64892c23d2a3c227d14a8f42b09b6e38c9ff5152fd5c48e98a22232495791677; the same O2 witness is included here, not a second registry result.

| Instance | Spin counts | Previous lower total | New certified lower total |
|---|---:|---:|---:|
| C2-R2.34804_q0_s0_none | 6+6 | -112.536452525348 | -106.080646262322 |
| N2-R2.07927_q0_s0_none | 7+7 | -166.220716838318 | -155.128354681011 |
| O2-R2.28241_q0_s2_none | 9+7 | -230.154135555144 | -216.710694497079 |

Exact total gains 6.455806263026, 11.092362157307, 13.443441058065 Ha. Exact per-electron normalization divides by actual electron count (12,14,16). These are fresh lower arguments; no previous pair/core correction added. No exact ground or literature-best claim.

## Geometric-series positive radial density features

Prolate ξ_i=(r_iA+r_iB)/R≥1, t_i=(ξ_i−1)/(ξ_i+1)∈[0,1). Triangle via midpoint:
1/r_ij≥2/[R(ξ_i+ξ_j)] = (1−t_i)(1−t_j)/[R(1−t_i t_j)]
= (1/R) Σ_{k≥0} f_k(t_i) f_k(t_j), f_k(t)=(1−t)t^k.
Every feature nonnegative, hence truncate to k=0,1 for rigorous lower. (Infinite coordinate limits handled by continuity.) Since f0=2/(ξ+1)≥1/ξ for ξ≥1, the first feature is itself stronger pointwise than the previous density kernel. Sum every unordered electron pair once. For each k square completion gives
Σ_{i<j} f_k(t_i) f_k(t_j) = [(Σ_i f_k)^2−Σ_i f_k²]/2
≥ Σ_i (q_k f_k(t_i)−f_k(t_i)^2/2)−q_k²/2.
Selected exact (q0,q1)=(97/10,19/10) for C2, (221/20,12/5) for N2, and (257/20,53/20) for O2. Define Udim(t)=Σ_{k=0,1}(q_k f_k−f_k²/2). Since 0≤f0≤1, 0≤f1≤1/4, and q0≥1, q1≥1/8, each summand nonnegative. Exact maximum upper Umax=q0−1/2 follows from
U(0)−U(t)=t(q0−1−q1)+t²(q1+1/2)+t²(1−t)^2/2≥0
on [0,1], because q0≥1+q1. Replayer independently verifies polynomial identity. No approximate maximizer assumption.

Thus full pair interaction lower is Σ_i Udim(t_i)/R−(q0²+q1²)/(2R), retaining some repulsion from all valence/core electrons, not just projected core. To preserve separation:
(ξ²−η²) Udim/R ≥ [ξ² Udim(t)−η² Umax]/R.
The separated potential obtained by dividing by ξ²−η² is bounded: the difference from U may be negative, but Umax−U(t)=O(t)=O(ξ−1), and η²/(ξ²−η²)≤1/(ξ²−1), so difference is bounded at both nuclei and elsewhere (including ξ→1 and |η|→1). The lower form inequality is valid even if this separated potential is not everywhere positive; the original Udim is nonnegative, but only the inequality and boundedness are required. No second subtraction of core pair corrections.

## Exact screened spectral ranks

Reuse Coulomb dilation by factor Z/3, scale s=(Z/3)^2, R'=ZR/3 and dimensionless ξ,η unchanged. The physical prolate h−T form transforms to unweighted Sturm sum with, for negative scaled energy T, p²=−T R'²/2:
A_m=−∂[(ξ²−1)∂]+p²ξ²−6R'ξ + (R/2) ξ² Udim(t) + m²/(ξ²−1),
B_m=−∂[(1−η²)∂]−[p²+R Umax/2]η²+m²/(1−η²).
The R prefactors here are actual physical separation, not R'. Exact multiplication by (1−t)² makes radial addition polynomial R(1+t)^2 Udim(t)/2. This is a modification of regular potential only; asymptotic ξ² p² confining, finite endpoint regular plus centrifugal. Bounded original physical screening term preserves the prolate form/core/density arguments. SPECTRAL_THEOREM.md gives physical-to-unweighted negative-index reasoning.

Use the same recursive radial SUSY/Sturm chain as the previously audited higher-shell method: for a=ξ²−1, A_m=−∂a∂+W+m²/a, positive g=a^{m/2}exp(∫L), Q=√a(∂−g'/g). Exact residual B=W−a(L²+L')−(m+1)a'L−m(m+1)≥μ via rational Bernstein covers on compact t. Partner QQ* has centrifugal (m+1)²/a and W_next=a(L²−L')+m a'L+m(m+1). Polar decomposition plus dim ker Q≤1 yields λ_n≥Σ_{j=0}^n μ_j. Form domain justification for arbitrary m: near y=ξ−1=0, w=√a f for f in maximal Q* domain, solve (g w)'=g e (e=−Q*f∈L²). Since g∼y^{m/2}, nonzero integration constant would force f∼y^{−(m+1)/2} non-L². Thus Cauchy gives |w(y)|²≤C y∫_0^y|e|²; compact epsilon-cutoffs graph error vanishes. At infinity scale cutoff and L² tail suffice. Compact graph core identifies partner with Friedrichs form, and confining p² ξ² tail + local weighted Rellich imply discrete radial eigenvalues.

Associated-Legendre angular basis P_l^m with l≥|m|, norm 2(l+m)!/[(2l+1)(l−m)!], kinetic l(l+1). η² couples |i−j|≤2; tail l≥L floor L(L+1)−[p²+R Umax/2]+r_n>0 given radial eigen floor r_n. Exact finite-tail Schur lower and rational LDL bound negative angular count for each radial index; stop at first zero angular count by radial eigenvalue monotonicity. Count m>0 twice, stop all higher m at first m ground count zero by monotonic centrifugal forms. All physical spectral ranks below selected T thereby bounded; independent replay uses full logarithmic derivative including singularities, symbolic polynomial cancellation, and direct associated Legendre Rodrigues moments instead of recurrence. No numerical eigensolver output used as a certified lower.

## Many-electron Pauli bound

Selected exact scaled thresholds:
* C2: r0 −4.28, r2 −1.145, r3 −.968, r5 −.935.
* N2: r0 −4.30, r1 −4.295, r2 −1.145, r3 −.98, r5 −.945, r6 −.942.
* O2: r0 −4.32, r2 −1.065, r3 −.975, r5 −.968, r7 −.9665.
For increasing thresholds T_i and rank count r_i with r0=0, screened h/s≥T0+Σ (T_i−T_{i−1})(I−P_<T_i). On antisymmetric spin wedge^n, dΓ(P)≤min(n,r_i). Sum both spin sectors:
lower = s [N T0 + Σ Δ_i (max(n_up−r_i,0)+max(n_dn−r_i,0))] + Z²/R −(q0²+q1²)/(2R).
Exact rational endpoint rounded down at 1e−12 total. Independent checker verifies official source hash, spin and geometry, exact q positivity/max, exact modified spectral counts and final strict comparison.

## Numerical feature screening and limitations

Three molecules tested numerically on same screened separable lower Hamiltonian, **not exact lower values**:
* C2: f0 alone ~−106.568, f0+f1 ~−105.835, f2 adds ~.0175, f3 adds ~.0006.
* N2: f0 alone ~−156.182, f0+f1 ~−154.884, f2 adds ~.0372, f3 not better in bounded proposal optimization.
* O2: f0 alone ~−217.962, f0+f1 ~−216.472, f2 adds ~.0305, f3 not better.
All compared to previously certified all-valence density floors, not stale original registry. Higher f_k vanish increasingly near t=0 where core/nearby valence density dominates, peak shrinks k^k/(k+1)^(k+1), and square completion pays q_k²/2R. The small extra gains are not worth more exact spectral checks yet. Nonwinning bounded optimizer results do not prove impossibility or global optimum. Selected all three f0+f1 witnesses use rational coefficients, exact Umax and exact rank floors. Other feature counts remain numerical-only hypotheses. O2 was the initial independently replayed pilot before transfer to the other two physically distinct molecules; all 15 selected rank certificates independently replayed in aggregate. No extra equivalent named-basis copies.

Python standard library + SymPy for replayer; optional numerical proposals need SciPy/NumPy. From clean extraction:
    sha256sum -c SHA256SUMS
    python replay.py
