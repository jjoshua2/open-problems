# Local LP-mask Fourier derivative bounds without inverse-sixth force mixture
2027-01-02. Source-only conditional finite lemma, following the published signed-main rectangle obstruction/local LP mask proposal at research-index 9b9b5a83ef8597bc4767d0dffa29615f964f79fd (exact reviewed source SHA 4fb74f2746797fd15d36e810a241796e8f69d7e1193351d66381beac7b096574). Use its exact primary normalization, the independently reviewed PRIMARY-GN-QUANTITATIVE-RESIDUAL-SUBSET-CHARGE.md fourth/second derivative Gram envelope, and FINITE-CLIPPED-GN-LINEAR-DEFECT-NONWIN.md exact polynomial field F=A Sg−B SJSg. This completes bounded linear-defect estimates for the two local LP trace-mask derivative contributions, but does not prove small constants, eliminate the separate raw-J derivative, or establish a finite energy endpoint. No catalogue or target arithmetic.

## 1. Fourier local row and a stronger capped subset estimate

Let μ(t)=1/(a√π√t), f_w(t)=c√t exp(−λt), λ>0, E_F,t=Σ_{k≠0} c_t(k)|ρ_k|², c_t=hat f_t/(2N), ξ_k=2πk. D_F=N⁻¹∫ E_F,t μ. Source Fourier-positive f_t is real radial Schwartz. Let P_t(x)=Σ_{l∈Λ} f_t(x+l) be its actual periodization; Poisson in density-one area N gives P_t(x)=N⁻¹ Σ_k hat f_t(k)e^(iξ_k x). Define R_j(t)=2 Re Σ_{k≠0} c_t(k)e^(iξ_k x_j) conjugate(ρ_k), r_j=∫ f_w R_j. The zero mode is explicitly excluded and constant; origin and own nonzero lifts are constants in the coordinate derivative. No minimum-image replacement.

Use previously established raw support cap A_j≤H, own-lift S_per≤19/d³ and d≥r*=H^(-1/3). For m=0,1,2 define M_m(t)=sup_{r≥r*}r³||D^m f_t(r)||, operator directional derivative norm (m=0 absolute value). Put G_m(t)=½[||D^m f_t(0)||+(H+S_per)M_m(t)] for m=0,2, and C_m,w=∫ (f_w²/μ)G_m dt. These are finite: small-t Gaussian scaling gives M_m=O(t^((m−3)/2)), origin O(t^(m/2)), and f_w²/μ=O(t^(3/2)); source residual Fourier small/large scale Schwartz estimates bound the corrections and give integrable large-t decay. All constants are for the actual pinned minorant, not a replacement Gaussian.

For any subset I of capped labels and arbitrary real scalars a_j, the Fourier Gram Σ_{k≠0}c_t |Σ_{j∈I}a_j exp(iξ x_j)|² is nonnegative and no greater than the all-mode Gram: the only removed zero-mode term is nonnegative. The full Gram has kernel P_t/2. Its absolute row sums on I are bounded by G_0, including once the origin and own nonzero images separately. Thus the restricted Gram ≤G_0 Σ a_j². In particular for any capped subset B with fraction p,
|Σ_B R_j(t)|≤2√(E_F,t G_0(t)|B|).
After weighted Cauchy, |N⁻¹ Σ_B r_j|≤2√(p C_0,w D_F). Hence the fraction of **capped** tags with r_j≥r_0>0 satisfies p≤K_r D_F, K_r=4C_0,w/r_0². This estimate replaces the earlier uncapped subset bound only on the actual capped support; it does not bound every discarded tag globally. Retain the previous uncapped bound for global mask-loss counting if needed. For the derivative estimate the stronger capped inequality applies because a nonzero derivative of a smooth product is supported where its remaining factors and transition factor are positive; at endpoints derivative vanishes. By the existing concavity proof, d_j≤d_1, r_j≤r_1 with d_1+r_1≤g guarantees A_j≤H. No circular need to assert cap before defining the mask.

## 2. Projected Fourier diagonal derivative, charged to D_F

Differentiate R_j(t) in its own coordinate. The derivative of conjugate(ρ_k) from its same label cancels in the real part (pure imaginary), leaving
∇_j R_j =2 Re Σ_{k≠0} c_t iξ_k e^(iξ_k x_j) conjugate(ρ_k).
For real vector field v_j supported on any capped I, the sum v_j·∇_j R_j is a Fourier inner product. Its squared absolute value is ≤4 E_F,t Q_v(t), Q_v=Σ c_t |Σ_{j∈I} i(ξ·v_j)e^(iξ x_j)|². This positive Gram has mixed Hessian kernel −D²P_t/2; zero mode vanishes exactly, including upon differentiation. The absolute block-row bound G_2(t) yields Q_v≤G_2||v||². Integrated Cauchy and Euclidean duality at the fixed configuration give
||1_I(∇_j r_j)_j||² ≤4 N D_F C_2,w.
This is a diagonal-coordinate gradient bound, not the full all-coordinate derivative of the r vector. It retains actual Fourier structure factors, so there is no inverse-sixth positive mixture and no transition-count loss.

## 3. Off-diagonal derivative and periodic J product

For i≠j, ∇_i R_j=−∇P_t(x_j−x_i) (the removed constant zero mode has derivative zero). In particular own lifts never occur in this off-diagonal derivative. At capped j let b_ij=Σ_l |x_i−x_j+l|⁻³, Σ_{i≠j} b_ij=A_j≤H. Then absolute summation gives ||∇_i r_j||≤ b_ij C_1,w where C_1,w=∫ f_w M_1 dt; small-t M_1=O(t^-1), so it is integrable, as are large-t tails by the same source. With actual signed J_ij and block norm ≤2b_ij, we get
||Σ_{i≠j} S_i J_ij ∇_i r_j||≤2 H² C_1,w,
for arbitrary 0≤S_i≤1 (transpose convention equivalent since these blocks symmetric). All cross-lifts are included in b_ij²; nothing assumes pair-image equality or cancellation of individual terms.

There is a second independent, possibly sharper bound. Define O_m(t)=||D^m f_t(0)||+S_per M_m(t), m=0,2. At every real x, Fourier positivity and Cauchy over k≠0 imply
|u·∇P_t(x)|²≤[(1/N)Σ_{k≠0}hat f_t(k)]·[(1/N)Σ_{k≠0}hat f_t(k)(ξ_k·u)²] ≤O_0 O_2
for every unit u. The first bracket is P_t(0)−hat f_t(0)/N≥0; the second is −D_u²P_t(0)≥0. Bound the actual origin and own nonzero lifts using d≥r*, so neither H nor arbitrary particles enter this latter kernel bound. Let C_self,w=∫ f_w √(O_0 O_2) dt; small-t integrand O(t^-1/2), large-t finite as before. Thus also ||Σ S_i J_ij ∇_i r_j|| ≤2H C_self,w. Define Z_r=2H min(H C_1,w,C_self,w). This is a rigorous upper envelope; no claim it is numerically favorable or that the signed inner sum is usually that large. In contrast to the vetoed conservative Uε term this uses first derivatives of the primary smooth f_t and only the mild weight f_w, with no inverse-sixth mixture.

## 4. Consequence for polynomial-field divergence

Retain the existing GN field F=A Sg−B SJSg, W=C², S=C⁴, ||Cg||≤2√(LND), capped principal J operator norm≤4H, diagonal block norm≤2H. C contains product of direct local d and signed Fourier r cutoffs and any separate premium factors. The quintic transition derivative satisfies |χ'|≤15/(8Δ); therefore the derivative contribution of one scalar factor to S_j has absolute scalar multiplier ≤(15/(2Δ)) C_j (other factors ≤1, and C_j³≤C_j). Let Δ_r=r_1−r_0>0. Divergence terms with derivative on the outer S_i multiply Ag_i−BΣ_j J_ij S_jg_j; restricted weighted vector norm ≤2√(LND)(|A|+4BH). The diagonal part of derivative on the inner S_j contributes the extra 2BH. Applying §2 yields absolute cost per particle bounded by
C_r,outer D = [30/Δ_r](|A|+6BH)√(L C_2,w) D,
where √(D D_F)≤D. The offdiagonal part of derivative on inner S_j is supported on actual capped r-transition tags, so §1 and §3 with Cauchy give per-particle absolute cost
C_r,inner D = [15B/Δ_r] Z_r √(L K_r) D.
Indeed Σ_transition |C_j g_j|≤2N√(L D p), and p≤K_rD_F. The two terms cover all derivative placements of the Fourier trace mask, not derivatives of the independent premium masks or J itself.

For the direct d mask, let K0=sup f_w/μ and C_gamma,w=∫ f_w sup_{r≥r*}r³γ_t dt. The prior local LP proof has Σ d_j≤2N K0 D_d and |∇_j d_j|²≤4 d_j H C_gamma,w. Therefore the corresponding outer+diagonal-inner cost is
C_d,outer D = [15/Δ_d](|A|+6BH)√(8 L H C_gamma,w K0) D.
Its offdiagonal inner cost remains the previously reviewed (60B/Δ_d) H^(3/2)√(2 L C_gamma,w K0) D from actual pair-gap Cauchy. All four local mask groups are now bounded linearly in D. Their sum is an explicit coefficient for the local trace-mask derivative portion only. No term spends kinetic twice.

## 5. Limitation / next step

The raw J derivative in div F is still the previous actual third derivative contraction −B Σ_j S_j g_j·Σ_i S_i∇_j A_i. It concerns genuine inverse-cube trace A_i, not filtered local trace d+r, and must not be replaced by §2. Its old projected trace-force / missing-mask argument may still veto finite materiality. Also the independent GN residual-premium masks and the global harmonic trace/anisotropy lower baseline need their own bounds. The new capped subset inequality helps derivative cost, not global loss from uncapped configurations. All constants here are finite but unevaluated; no claim C_eff/t<100/7 or that the actual finite catalogue is improved. This is a distinct exact local-trace-mask derivative mechanism suitable for independent review, not a parameter retune or assertion that a finished finite Wigner proof exists.
