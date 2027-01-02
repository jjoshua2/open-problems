# Mask-weighted Hessian spectral main with diagonal absorbed and exact remaining commutators
2027-01-02. Distinct analytic alternative after weighted planar third-site/local scalar screen 76975d1ad8c1078a8794db2a1b0a146cf19466e1c8095e08da6672bcc1bec9f1 and earlier signed incidence main 993216f4e5c95b4f1a8d7de3ab00d1cf9c9bbde8658f5cce12931fb4dee31828. No catalogue or new configuration. This is an exact decomposition plus a conditional signed spectral subterm; remainder and full gate not solved.

Let support I=C_i>0, with masks zero-extended. M=C², S=M²=C⁴, z=M g, ρ=α/M (zero outside), v=α g=ρ z, w=Cg. K=M J_I M, Kdiag=M (Jdiag)_I M=S Jdiag, T=K+Kdiag. Exact prior Y=α(A g−B J_I Sg)−B S Jdiag v becomes
 Y=(A I−B T)v−B[ρ,K] z.
Proof α J Sg=ρ M J M z=ρ K z=K v+[ρ,K]z. This absorbs the prior explicit J(1−S) residual and diagonal −S Jdiag v into one symmetric weighted operator, but introduces a different ratio commutator; no term discarded. At quintic C=χP, p=−α/C=120χ²P³s²(1−s)²/Δ, hence |ρ|=p/C=120χP²s²(1−s)²/Δ, continuous zero extension. Also |α/C³|=p/C²=120P s²(1−s)²/Δ≤15/(2Δ), useful for masks small. Comm term block [ρ,K]z_i=Σ_j(ρ_i−ρ_j) C_i² C_j³ J_ij w_j (i≠j). True local ratio-difference and periodic Hessian paired angular estimates can apply; no assumption ρ constant.

Radial D maps unordered all-lift edges to sqrt(r^-3) u·(x_i−x_j), with columns on support. Liso is isotropic edge Laplacian; D*D=(J_I+Liso_I)/3, 0≤Liso_I≤2H I. Therefore exact weighted Gram
 (D M)*(D M)=(K+M Liso_I M)/3
 =(T+M(Liso_I−Jdiag)M)/3.
Let H_-≥max_i max(0,−λ_min Jii), H_+≥max_i max(0,λ_max Jii), each restricted to support. H_-≤H, H_+≤2H by literal Hessian blocks. Thus T spectrum lies [−2H−H_-,4H+H_+] and (D M)*(D M)≤(T+(2H+H_-)I)/3. For the signed main polynomial acting behind D M,
 ||D M(A I−B T)v||²≤Λ_T ||v||²,
 Λ_T=max over x in above spectrum [(x+2H+H_-)/3](A−B x)².
This is a true weighted radial Gram spectral comparison, not assuming M and J commute. Illustrative η=0 β=B H/A=1/12 and worst H_-=H,H_+=2H, set y=x/H. Cubic (y+3)(1−y/12)^2/3 on [−3,6] reaches interior y=2 with value125/108, endpoints0,3/4. Hence Λ_T=(125/108) H A² vs ordinary A-alone radial bound2H A². Norm factor sqrt(125/216)≈.761; smaller than full triangle but spectral saving not the earlier .686 because diagonal now absorbed.

Actual D(A−BT)v, not just D M(A−BT)v. Exact split into that polynomial plus D(I−M)(A−BT)v. With ||D||≤sqrt(2H), (I−M)T=(I−M) M(J_I+Jdiag)M and ||(I−M)M||≤1/4, ||J_I+Jdiag||≤6H, gives
 ||D(A−BT)v||≤sqrt(Λ_T)||v|| + sqrt(2H)[ A||(I−M)v|| +(3/2) B H ||M v||].
All new remainder norms are actual weighted p factors on w; no replacement by unrelated q maxima necessary. The low-M coefficient (1−M)p vanishes at both exact full mask and zero mask; use a true local scalar max if a prospective full expression is assembled. This split alone may lose spectral gain; do not infer better uniform coefficient until actual rooted bound. The ratio commutator [ρ,K] remains separate. One may instead bound all through direct weighted edge Schur as earlier, but do not count the spectral and edge approaches cumulatively.

Explicit edge-specific inner term from prior pair bracket is still −B J_ij(S_i v_j−S_j v_i), not absorbed into T. For the selected physical lift e, with J_ij contribution −h_e and u_e^T h_e=2b_e u_e^T, its exact radial contribution equals
 −2B b_e Sbar u_e·(v_i−v_j)+B b_e(S_i−S_j)u_e·(v_i+v_j),
 where Sbar=(S_i+S_j)/2. This exhibits a negative edge-local multiplier on the same signed incidence. However with edge-dependent W=b_e Sbar, its cross term against D(A−BT)v is not guaranteed nonnegative simply from W≥0 and T symmetric; the operators do not necessarily commute. Cross-lifts separately remain. A valid combined spectral estimate would need weighted Gram control involving D^* W D and T, or an explicit actual mask/angle variation bound. No free deletion of these terms. This is a prospective structural reformulation, not complete new force bound, and independent review requested only for exact identities and conditional polynomial/cap estimates.
