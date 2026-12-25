# Positive geometric density-feature lower: B2, Be2, F2, Li2 physical transfer

Four distinct neutral all-electron continuum QMBL molecules, unchanged official sources from pinned commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and Apache license. Latest exact baseline registry a6099d03a166f923e720e7f2c7006880accec428. These are physically distinct molecules from the C2/N2/O2 parent method; closely duplicated Li2 R=5.0508599857 geometry is not counted here.

| Instance | Spin counts | Previous lower total | New certified lower total |
|---|---:|---:|---:|
| B2-R3.00504_q0_s2_none | 6+4 | -78.272651060104 | -67.824180357164 |
| Be2-R4.64873_q0_s0_none | 4+4 | -43.818491129225 | -39.455145963075 |
| F2-R2.66999_q0_s0_none | 9+9 | -335.310785217561 | -294.246055355103 |
| Li2-R5.051_q0_s0_none | 3+3 | -22.305194379797 | -20.254554345675 |

Exact total gains 10.44847070294, 4.36334516615, 41.064729862458, 2.050640034122 Ha, respectively. Physical per-electron normalization by actual N=10,8,18,6. These are fresh all-pair density lower arguments; no previous core or angular pair correction added. No exact ground or literature-best claim.

## Geometric-series positive radial density features

Prolate ξ_i=(r_iA+r_iB)/R≥1, t_i=(ξ_i−1)/(ξ_i+1)∈[0,1). Triangle via midpoint:
1/r_ij≥2/[R(ξ_i+ξ_j)] = (1−t_i)(1−t_j)/[R(1−t_i t_j)]
= (1/R) Σ_{k≥0} f_k(t_i) f_k(t_j), f_k(t)=(1−t)t^k.
Every feature nonnegative, hence truncate to k=0,1 for rigorous lower. (Infinite coordinate limits handled by continuity.) Since f0=2/(ξ+1)≥1/ξ for ξ≥1, the first feature is itself stronger pointwise than the previous density kernel. Sum every unordered electron pair once. For each k square completion gives
Σ_{i<j} f_k(t_i) f_k(t_j) = [(Σ_i f_k)^2−Σ_i f_k²]/2
≥ Σ_i (q_k f_k(t_i)−f_k(t_i)^2/2)−q_k²/2.
Selected exact (q0,q1)=(33/4,3/2) for B2, (137/20,21/20) for Be2, (149/10,11/4) for F2, and (26/5,3/4) for Li2. Define Udim(t)=Σ_{k=0,1}(q_k f_k−f_k²/2). Since 0≤f0≤1, 0≤f1≤1/4, and q0≥1, q1≥1/8, each summand nonnegative. Exact maximum upper Umax=q0−1/2 follows from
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
* B2: r0 −4.285, r2 −1.115, r3 −.965, r5 −.935.
* Be2: r0 −4.305, r2 −1.04, r3 −.962.
* F2: r0 −4.345, r2 −1.008, r3 −.995, r6 −.987.
* Li2: r0 −4.275, r2 −1.102.
All 13 selected rank certificates independently exact replay. Final endpoint rounded outward downward at 10^-12 total.

## Numerical screening and limitations

Numerical estimates of the weaker separable one-body operator, not exact lower values, guided rational q choice. f0-only versus f0+f1: B2 −68.0091 vs −67.6653; Be2 −39.5414 vs −39.4212; F2 −295.0911 vs −293.7088; Li2 −20.2767 vs −20.2273. All comparisons to latest exact prior core-shell floors. Same two features and proof for all four; no further small higher-feature polish. All selected spectra independently exactly replayed, numerical tests merely proposal screening.

A separate bounded relative-angle positivity hypothesis screen is documented in RELATIVE_ANGLE_SCREEN.md, with original code and all numeric nonwins in angle_screen/. It is **not** part of the four selected rigorous bounds.

Replay with Python standard library + SymPy; optional proposal scripts require SciPy/NumPy:
    sha256sum -c SHA256SUMS
    python replay.py
