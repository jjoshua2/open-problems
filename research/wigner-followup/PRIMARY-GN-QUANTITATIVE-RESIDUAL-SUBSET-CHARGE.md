# Quantitative Gauss–Newton residual charges from positive quartic Taylor majorant and Fourier subset sampling
Source-only mathematical result, 2027-01-01. No catalogue/target computation or numerical optimization. Extends exact GN residual architecture SHA9d932fca35e61b963bfc0d80a78bbd916d17bd8ce68bf83a8dc67afe789d6483 and finite metric lemma SHA7b6f1d74ff5f6b52c55ccbab6692639ceddeb3456e4f3bba4881b9321b6231e8. This gives actual **linear high-premium fraction** bound at trace-capped sites from primary nonnegative energies, without finite-ball reconstruction for the GN premium, as well as controlled local cutoff derivatives. Constants are explicitly defined by source derivative integrals but not numerically evaluated; no useful finite coefficient asserted. Independent review required.

## 1. Exact measurable primary scale choice and true integrals
Prior finite-quadrature proof deliberately avoided measurable selection. Here use the actual explicit construction, to integrate separate positive direct and Fourier subset charges simultaneously (not a sum of individual limsups). At primary openai/math commit a2bbc6fd79ca59f967fa6599169d1e688ca75185, exact new refetched source:
 Construction/ActualCorrection.lean d3437b200e94b5a01e036c8f035da2ba09626810;
 Construction/ConcreteSchur.lean e4b0708bcf38abc14417c9b426ad06916b3add71;
 Construction/Schur.lean 9a4d5e44788220ad228d9b759038be571814e68b;
 Envelope/TargetEnvelope.lean c3ba10655f2bb44cd1a135f3e157fb13e202cacc;
 Certificate/TargetInterval.lean ac3606a60f77ac3b765de247e56e5180245dace3.
Also Basic/ActualInput/Normalization/GaussianPair exact pins from finite metric note. ActualParameter z and finite target coordinates are continuous functions for z>0 (finite algebra/exponentials). Tail target coordinates gaussianTarget(h,z,n,d) likewise continuous per coordinate; source gaussianTarget_pair_bound dominates each node pair by targetEnvelope(h,n), source summable_targetEnvelope proves these bounds summable uniformly 0<z≤Z. Hence tailTarget continuous in ℓ¹ by dominated convergence for sequences z→z0>0. Actual finite approximation and residual continuous in finite/ℓ¹ norms. Source ActualCorrection approximationTailResidual uses this target plus fixed continuous linear Call/Aall operators of finiteApprox and a fixed constant column. Actual correctionTail and correctionFinite from ConcreteSchur use Schur.tailSolution/finiteSolution, built of fixed continuous linear maps and fixed Neumann continuous linear operator (Schur.neumann definition, convergent by split norm proof), so continuous in residual inputs. ActualTail and ActualFiniteError are finite linear combinations of those. The actualInput coefficients therefore continuous in ℓ¹ on 0<z≤Z; proof arguments do not affect values. Uniform spatial Schwartz seminorm estimates from prior finite metric lemma are linear in coefficient ℓ¹ norms, hence both actualSchwartz sides continuous in those seminorms there. For small α exact reciprocal branch is continuous by explicit Gaussian and large pair at 1/α; possible branch jump at α=1 irrelevant to Borel measurability. Thus h_t, derivatives through any fixed order, and hat f_t are Borel jointly in t and spatial arguments; γ piecewise definition measurable also. This authorizes ordinary nonnegative integrals/Tonelli for each separated premium, not a generic abstract minorant selection or sum of separate limsups. All convergence uses the earlier finite-metric envelopes, no new numerical target.

Use exact RIGIDITY normalization: μ(dt)=dt/(a√π√t), E_t=L/2, c_t(k)=hat f_t(k)/(2N) for k≠0, ξ_k=2πk, ρ_k=Σ exp(iξ x_i). Total E=ND=∫ E_t μ, separate nonnegative D_d=(1/N)∫Σ_unordered h_t μ and D_F=(1/N)∫Σ c_t|ρ|² μ, sum D. Direct positive premium P_d,i=2∫Σ_other-label lifts σ_t(r) μ; Fourier P_F,i=∫m_t,i μ, m=max(0,λmax M_t,i) from exact GN residual identity. These actual integrals now finite per fixed distinct configuration by prior envelopes, so can choose q_new=q+P_d+P_F and same unconditional direct moment≤4D. Exact ideal premium zero. No derivative of P_d needed for the theorem below.

## 2. Exact scalar quartic certificate for direct positive radial residual
Let h nonnegative C⁴ on interval [r−δ,r+δ], δ>0, h0=h(r), p=h'(r), q=h''(r), s=h'''(r), M=sup on interval |h''''|. Define
  M_eff = M + 24[ |p|/δ³ + |q|/(2δ²) + |s|/(6δ) ].
Then the real quartic polynomial P(z)=h0+p z+q z²/2+s z³/6+M_eff z⁴/24 is nonnegative for **all real z**. For |z|≤δ this is exact Taylor upper of nonnegative h(r+z) because fourth remainder magnitude≤M|z|⁴/24. For |z|≥δ its added nonnegative quartic term dominates absolute values of all three lower monomials, leaving h0≥0. No sign inversion of Taylor inequality. If h0>0, factor this nonnegative real polynomial as |A+B z+C z²|² (polynomial root factorization: each real root has even multiplicity, nonreal conjugate pairs split between complex factor and conjugate, positive leading coefficient; deg2/constant cases with C=0 included). Rotate factor so A=√h0 real. Matching exact coefficients gives p=2√h0 Re B, q/2=|B|²+2√h0 Re C, |C|²=M_eff/24. Therefore
  p²/(4h0)−q/2 =−(Im B)²−2√h0 Re C ≤√(M_eff h0/6).        (Q)
At h0=0 source GN γ=h''/2, radial residual zero, so (Q) with chosen γ also holds. This is an exact real scalar square-root control with local derivative majorant, not division by an unknown small gap.

For tangential residual, L=sup_|r′−r|≤δ |h''|, prior local self-bound γ≤G=max(L/2,|p|/(2δ)) follows from Taylor step min(|p|/L,δ) and h≥0 (zero/infinite cases handled as previous finite metric proof). Thus |p|/(2r) ≤√h0 √G/r, extended by zero at h0=0. Combining both positive eigenvalues of R_t,
  σ_t(r) ≤√h_t(r) K_t(r),
  K_t(r)^2 := M_eff,t(r)/6 + G_t(r)/r².                    (DIRECT)
Here G_t(r) is scalar local majorant, not the earlier quadratic G_t(b); definitions explicit. All derivatives are actual ordinary radial derivatives. This estimate treats all radial positions, not only near a contact, and captures linear |distance-to-node| automatically through sqrt gap. For far modified h_t^f, use it only away from cap interfaces (next section), so C⁴ premise is respected.

## 3. Direct premium charge on actual trace-capped tags
Fix H_cap>0, define capped tags A_lift,i≤H_cap. Then every other-label source lift incident to such i has r≥r0=H_cap^-1/3; own nonzero images also satisfy this if A_lift includes them. Fix δ=min(1,r0/4). For far regularized split optionally require H_cap<R^-3, and additionally δ≤(r0−R)/2; then all needed radial intervals lie strictly above core R, so h_t^f=h_t there and DIRECT applies without differentiating piecewise core interfaces. Ideal H≈T<9 and R^-3>9 satisfy this scope, but no finite H tuned here.

Define source constant
  C_d=∫ sup_{r≥r0} r³ K_t(r)^2 μ(dt).
It is finite: local derivative bounds through order4 of h_t from prior uniform primary Schwartz envelope; r′≥r0/2 and r′ comparable to r on interval. For large t Gaussian derivatives have polynomial-t times exp(−c(r0)t) weighted spatial envelope, f_t weight O(t e^-t); small t direct gap h_t=α^-1 p.second has uniform Schwartz seminorm exponentially small in 1/t. Thus sup r³ K² has integrable high/low tails. This is an explicit source-defined finite constant, no value certified. With ℓ_i^d=∫Σ_all off-origin lifts h_t μ, actual nonnegative local direct defect, mean ℓ_i^d=2D_d. For capped i, use (DIRECT) and joint Cauchy over lifts and t:
  P_d,i =2∫Σ_other-label σ_t μ
    ≤2 sqrt(ℓ_i^d) sqrt(∫Σ K_t² μ)
    ≤2 sqrt(ℓ_i^d H_cap C_d).
Hence mean over capped tags P_d²≤8 H_cap C_d D_d. This is actual force-metric residual control by positive local energy, not squared radial shortfall/neighbor count. It remains uniform in N, period shape, and cluster counts on capped tags; uncapped tags not claimed controlled.

## 4. Fourier onsite positive premium subset charge (fourth derivative kernel)
Fix any subset B of trace-capped tags in one configuration, p=|B|/N. At each t choose real u_i unit in maximal positive eigendirection of M_t,i for i∈B, or zero if eigenvalue≤0; no measurable eigenvector choice needed, inequality pointwise independent of choice. Then exact
  Σ_{i∈B} m_t,i = Re Σ_{k≠0} c_t(k) ρ̄_k Σ_{i∈B} (ξ_k·u_i)^2 exp(iξ_k x_i)
  ≤ sqrt(E_F,t) sqrt(Q_B,t),
where E_F,t=Σ c_t|ρ|², Q_B,t=Σ c_t |Σ_{i∈B}(ξ·u_i)^2 exp(iξ x_i)|²≥0.
By Fourier identity, Q_B,t=(1/2)Σ_{i,j∈B} Σ_{λ∈Λ} D_{u_i}² D_{u_j}² f_t(x_i−x_j+λ) (positive sign from i⁴=+1, ξ=2πk; zero mode killed by derivatives). This expression is a positive Gram but individual fourth derivatives can have either sign. Bound absolute row using ∥D⁴ f_t∥ directional multilinear sup:
  K_F(t)=∥D⁴ f_t(0)∥+H_cap sup_{r≥r0} r³∥D⁴ f_t(r)∥,
  Q_B,t≤(1/2)|B| K_F(t).
Each row includes origin once and all other lift terms bounded by A_lift≤H_cap, even if B configuration-dependent; no global packing assumption. Define C_F=(1/2)∫ K_F μ finite: large t primary Schwartz envelope through4; small t f_t=g_t−h_t, Gaussian fourth derivative scaling t² polynomial(s) e^−ts, sup r³ multiplier O(t^1/2), origin O(t²), h_t exponentially small. Thus integrable against μ near zero. Cauchy over t gives the exact actual subset inequality
  (1/N)Σ_{i∈B} P_F,i ≤ sqrt(p C_F D_F).
No factor √N, no replacement by global max Fourier amplitude, no unproved measurable eigenvectors. In particular capped fraction with P_F>η is ≤C_F D_F/η². This is a fourth-derivative counterpart of source Gaussian scalar row subset control, with exact signed Fourier coefficient and full period lifts.

Combining sections3,4 for arbitrary capped subset B,
  mean_{i in B}^N (P_d+P_F)
    ≤ sqrt(p)[sqrt(8H_cap C_d D_d)+sqrt(C_F D_F)]
    ≤ sqrt[p (8H_cap C_d+C_F) D].
Consequently
  fraction{A≤H_cap and P_d+P_F>η} ≤ (8H_cap C_d+C_F) D/η².   (PREMIUM)
All sums and energies physical total/per-particle factors checked. For far regularized subcore with H_cap<R^-3, same proof uses local h^f (identical to h on all incident intervals), global nonnegative D_d^f,D_F and D_f total, hence PREMIUM with D_f. This is much more direct than certifying a huge local triangular patch to make GN residual small: actual premium upper tail linear in energy defect. Constants unmeasured, may still be conservative; does not imply finite useful bound or control uncapped sites.

## 5. Local cutoff derivative implications (not full finite divergence gate)
The direct local defect ℓ_i^d is differentiable in tagged coordinates on trace-capped neighborhoods, with absolute source derivative integrability as proved. Weighted Cauchy over lifts/scales gives
  |∇_i ℓ_i^d|² ≤ ℓ_i^d · 4∫ Σ_other-label γ_t μ
                 ≤ 4 ℓ_i^d · H_cap C_γ
where C_γ=∫sup_{r≥r0} r³ max(L_t/2,|h_t′|/(2δ)) μ finite. Own-image energy terms constant in derivative. Therefore a squared smooth cutoff in ℓ_i^d, supported below fixed threshold η_d²/(4H_cap C_d), ensures P_d≤η_d, and its derivative quotient |∇χ_d|²/χ_d bounded by const·ℓ_i^d on capped support; state mean O(D_d). If C_d=0 trivial premium0. Fraction lost controlled by mean ℓ_i^d≤2 D_d and fixed cutoff threshold.

For P_F itself, use real-space M_t row to differentiate tagged coordinate off poles; own origin and own images constant. Directional derivative norm ≤(1/2)Σ_other-label ∥D³ f_t∥. For trace-capped neighborhood, derivative of integrated maximal-eigenvalue positive part bounded by H_cap C_3/2, C_3=∫sup_{r≥r0/2} r³∥D³ f_t∥ μ finite (small-t Gaussian scaling t^0 times μ integrable). Eigenvalue max and positive part Lipschitz; local tagged weak derivative valid, no eigenvector derivative. Thus squared cutoff in P_F with support below η_F and flat1 below η_F/2 has derivative ratio bounded on capped support, nonzero only when P_F>η_F/2; section4 bounds capped fraction linear D_F. A separate squared trace mask ensures A cap and derivative ratio controlled by prior trace upper-tail fraction. These masks avoid differentiating direct residual γ (which may have steep transitions near shallow minima) and avoid derivative of full q_new.

To get a finite quantum bound via constant denominator B=χ g/H′, also need original signed q_i (or a different base metric) ≤H′−η_d−η_F on cutoff support, baseline trace and metric margin. Existing local q/anisotropy controls and previous asymptotic proof address this qualitatively, but no competitive finite constants are provided here. The new theorem removes the giant-patch step specifically for GN premium, replacing it by exact direct/Fourier square energy charges with explicit source-dependent integrals. It is not yet actual finite-density materiality, no phase or catalogue result. Independent mathematical review required.