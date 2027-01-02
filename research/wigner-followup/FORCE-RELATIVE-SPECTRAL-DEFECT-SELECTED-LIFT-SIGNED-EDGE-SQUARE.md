# Wigner force-relative spectral defect and selected-lift signed edge square, exact conditional lemma
2027-01-02. Target-free successor to published joint force-square and algebraic obstruction at 7b03cfbbe94274c66fe496569832c48a59bd6d6c, prior exact joint commutator lemma SHA5e7399e98acd183b60587c4526f3a06c70c58e039798759adbf8585666025900 and independent review2d6d8006b6529dd9ead05ef74b25cb762d313cbd6d47ed60d4764ac3d0315348. Also inherits exact signed mask incidence and weighted-Hessian diagonal-absorbed spectral comparison at b02f9b70. No actual catalogue, target force/configuration, parameter fit, or numerical coefficient. This avoids treating the operator spectral variation as unrelated arbitrary z by using actual weighted relative force and directional diagonal curvature. The selected-lift edge sign can now be rigorously retained in its scalar leading part without a W,T commutation assumption; the quantitative force defect remains conditional.

## 1. Exact decomposition of the physical variance-like residual
Use identical source notation I=C_i>0, M=C², S=M², z=Mg, v=αg=ρz, T=M(J_I+Jdiag)M, α≤0, ρ=α/M on support and zero outside. Here g is the actual Coulomb potential gradient, not a free arbitrary vector in the formula. Denote F_i=S_i g_i=M_i z_i, zero extended. For any real λ define r=ρ(T−λI)z. Let h_e=b_e(3u_e u_e^T−I), b_e=|r_e|^-3 actual full periodic opposite-label lift. Define a_i=Σ_{j≠i,l} b_e≤A_i≤H on support, where A_i is the actual previous raw trace cap; if source trace includes same-label own-lift constants those are not differentiated. Exact Coulomb Hessian diag Jii=Σ h_e, offdiag Jij=−Σ_l h_e. Then for every supported i,
 r_i = (S_i Jii−λI)v_i + α_i R_i,     R_i=Σ_{j≠i,l} h_e(F_i−F_j),
 and r_i=0 outside. Proof M z=F, ρM=α so ρTz=α(J_I+Jdiag)F, and (J_I F)_i is exactly the displayed signed relative-force sum with F zero extended; α Jdiag F=S Jii v. No unsupported outside row norm. This is precisely r from the previous joint completion, not adding a second residual.

For g_i≠0 let q_i=g_i/|g_i|, q_i^⊥ its ninety-degree unit rotation. Put τ_i=S_i q_i^T Jii q_i, σ_i=S_i (q_i^⊥)^T Jii q_i. If g_i=0 set both zero (v_i=0), but retain α_i R_i even at such site; one cannot divide by |g_i|. Then pointwise exact
 |(S_i Jii−λI)v_i|² = |v_i|² [ (τ_i−λ)^2 + σ_i² ].
This uses the actual force direction, including its radial projections onto all lifts. In 2D write Q_i=Σ b_e exp(2i θ_e), θ_e edge orientation; Jii=(a_i/2)I+(3/2)Σ b_e T(u_e), T(u)=2uu^T−I. If q_i has polar angle φ_i then τ_i=S_i[a_i/2+(3/2) Re(e^-2iφ_i Q_i)], σ_i=(3/2)S_i Im(e^-2iφ_i Q_i) in the stated orientation. Thus τ_i∈[−S_i a_i,2S_i a_i]⊆[−H,2H], and σ_i is a genuine anisotropy angular torque; in exactly isotropic row Q_i=0 it vanishes. No assumption of global sixfold order. In particular actual collinear/equilateral/etc incidence is retained before taking norms.

## 2. Two independent true relative-force strain bounds and weighted variance
For every supported i, define ΔF_e=F_i−F_j, ℰ_i=Σ_{j≠i,l} b_e |ΔF_e|², ℛ_i=Σ b_e (u_e·ΔF_e)². Both are actual relative weighted force strains. Since (3uu^T−I)^2=I+3uu^T, ordinary weighted Cauchy yields
 |R_i|² ≤ a_i(ℰ_i+3ℛ_i).
A second, angular matrix Cauchy bound: for arbitrary unit t,
 |t·R_i|²≤[Σ_e b_e |(3u_eu_e^T−I)t|²]ℰ_i
 ≤[(5a_i+3|Q_i|)/2]ℰ_i.
The last eigenvalue follows Σ b u u^T has eigenvalues (a_i±|Q_i|)/2 in the plane. Sup over t proves the bound. Let U_i be the minimum of the two valid right sides. Unlike a global Hessian norm, it is zero whenever the actual weighted relative forces vanish on all incident lifts. Matrix form preserves angular cancellation/isotropy; the other form preserves actual radial strain fraction. All sums finite by the inherited row cap and finite dimensional support; on crossing edges only the supported i row is counted and F_j=0, no outside g cap.

For any nonnegative fixed site weights η_i (zero outside), Minkowski in weighted Euclidean space gives an explicit physical sufficient control
 ℓ_η(λ) := (Σ_i η_i |r_i|²)^1/2
 ≤ D_η(λ)+V_η,
 D_η(λ)²=Σ_i η_i |v_i|²[(τ_i−λ)^2+σ_i²],
 V_η²=Σ_i η_i α_i² U_i.
The diagonal part is exact prior to adding relative-force strain; no signed cross claim between those vectors. D_η is minimized by weighted mean λ_η=Σ η_i|v_i|²τ_i/Σ η_i|v_i|² when denominator>0; choose 0 if zero. At this optimum the first part is exact weighted directional-curvature variance plus torque square. This λ is an identity parameter only, not a Hamiltonian or fit parameter. All such means lie in [−H,2H]. For η_i=1, ℓ_1²=W_λ in the prior joint commutator-square bound, so this gives a direct force-geometric sufficient criterion for W_λ, not a uniform smallness assertion. The previous toy algebraic obstruction is consistent: absent small relative weighted-force strain and directional-curvature variation, the defect need not vanish.

Two other choices useful in the same actual setting. For η_i=2a_i, ||D r||²=Σ_e b_e [u_e·(r_i−r_j)]²≤2Σ_i a_i |r_i|²=ℓ_η². Here r outside zero and each unordered lift counted once; both endpoints in support contribute. For G=T+κI with κ=2H+H_− and inherited PSD, use D*D=(J_I+Liso_I)/3 if desired for exact state value. A convenient local diagonal majorant is
 ||r||_G²=κ||r||²+<M r,J_I M r>+Σ_i S_i r_i^T Jii r_i
 ≤Σ_i (κ+6 a_i S_i)|r_i|².
Indeed pair h_e≤2b_e I, yielding <M r,J_I M r>≤2Σ_e b_e |M_i r_i−M_j r_j|²≤4Σ_i a_i S_i |r_i|², and Jii≤2 a_i I gives remaining2. Thus use η_i=κ+6a_i S_i within I for local majorant, and η=0 outside. Same λ can be used consistently in all three norms; selecting one mean still leaves valid estimates for other weights. This is conditional on inherited PSD and full distinct-label periodic row caps; no inverse of G.

## 3. The previously unresolved selected-lift Gram sign: scalar leading term plus actual force defect
Exact previous pair-incidence term on lift e has chosen same-lift radial negative term −2B W_e(Dv)_e, W_e=b_e(S_i+S_j)/2. Here D has √b_e u_e·(x_i−x_j), W all nonnegative. Opposite variable S term and distinct cross-images remain separate. From exact Y=ρ(A−BT)z,
 Y=(A−Bλ)v−B r = a v−B r, a=A−Bλ.
Hence the signed coupled vector for the corresponding main and selected-lift first piece is exactly
 DY−2B W Dv=(aI−2B W)Dv−B D r.
This avoids introducing D(I−M)Y for this alternative full-D grouping; DO NOT add its earlier spectral-comparison remainder again or claim it vanished from that different decomposition. For fixed λ in [−H,2H], A>0, B≥0 and actual source B/A≤1/(12H) (L≥2H), a≥A−2BH≥5A/6. Every active edge with (Dv)_e nonzero has a supported endpoint, so b_e≤H, W_e≤H. Thus a−2B W_e≥2A/3≥0 and a−B W_e≥3A/4. No sign of <DY,W Dv> has been assumed. Actual diagonal edge multiplier has the EXACT nonnegative square saving
 ||(aI−2B W)Dv||²
  = a²||Dv||²−ℳ,
 ℳ=4B Σ_e W_e (a−B W_e) (Dv)_e²
 ≥3AB Σ_e W_e(Dv)_e²≥0.
This is sign-sensitive and actual radial-force-weighted; no replacement W by an unrelated scalar minimum. Outside/outside lifts have Dv=0, so do not require b_e cap there. At B>0 the saving is strictly positive when Dv≠0 because each nonzero Dv lift has W_e>0; no uniform positive lower fraction asserted. For B=0 it reduces exactly to main A field. For arbitrary λ outside interval, only exact identity remains without sign claim.

Thus valid conditional joint bound
 ||DY−2B W Dv||
 ≤ sqrt(a²||Dv||²−ℳ) + B [ D_{2a_i}(λ)+ V_{2a_i} ].
One can retain actual signed cross with D r instead of this last Minkowski. This handles true geometry without assuming D*WD commutes with T: the scalar leading term uses actual source-independent sign range, all noncommuting force variation isolated in r with physical estimate above. A concrete sufficient strict improvement over a||Dv|| when B>0 and ℳ>0 is
 B [D_{2a_i}(λ)+V_{2a_i}] < a||Dv||−sqrt(a²||Dv||²−ℳ)
 = ℳ/[a||Dv||+sqrt(a²||Dv||²−ℳ)].
This is a checkable conditional relative-force/curvature criterion; no claim it holds for all actual configurations or densities. In near-isotropic rows with nearly common directional curvature and small actual pair weighted relative-force strain in force-weighted norms, these are the specific sufficient smallness quantities. If Dv=0, saving zero and defect can still contribute; no divide by zero. Negative λ can make a>A so comparison here is to a||Dv||, NOT automatically smaller than A-only or earlier signed polynomial maxima.

## 4. Scope
Full direct mask divergence still has the opposite selected-lift variable S sum, cross-image J terms, other masks, Fourier/raw-J and premium/baseline; the previous algebraic counterexample bars bounded O((Δρ)²)-alone correction. No estimate relating the new relative-force strains uniformly to existing small defect or target-free parameter materiality has been established; only this genuine conditional geometric force relation and unconditional sign of SCALAR leading selected-lift multiplier under inherited B/A cap. If quantitatively estimating these terms, exploit actual local strain/torque/curvature variance, not separate worst-case envelopes or population averages. No catalogue row, target force, fit, or physical endpoint computed. Independent math review requested.
