# Wigner signed direct-mask divergence pair combination and Coulomb radial-incidence polynomial bound
2027-01-02. Distinct analytic route after actual signed integrated first-shell contact source enclosure38cd6402d03876184c046e0f6d52bc21b7253052413d2827c8d9d8171f6e9b27 and restricted fixed generic displayed diagonal veto2d3da73daf861f076bca4a6dfe3f79a692d51cabe422d79a6361ad884c5534d2. No target/catalogue, not parameter/cutoff tuning. Exact signs and conditional spectral gain for one combined main term; residual variable-mask/diagonal terms still open.

## 1. Combine all direct local d-mask derivative placements before absolute values
At fixed distinct periodic actual configuration retain previous GN polynomial field F=A Sg−B SJSg, S=C⁴ with site scalars 0≤C≤1, true g=∇V, J=∇²V symmetric Coulomb Hessian. The direct LP scalar d_j=Σ_other lifts P_w(r)+constant own images, P_w(r)=∫f_w h_t, all real and translation invariant. For distinct labels set q_ij=∇_i d_j=Σ_l P_w'(r_ij,l) u_ij,l with orientation x_i−x_j; q_ji=−q_ij including all period lifts and ∇_j d_j=−Σ_{i≠j}q_ij. Own-label images exactly constant. Let α_j the actual partial derivative of S_j with respect to d_j keeping every other scalar mask factor frozen; other mask contributions remain separate. Define v_j=α_j g_j, U_j=α_j (A g_j−B(J Sg)_j), J_diag block-diagonal J_jj, and Y=U−B S J_diag v (all site scalars commute with same-site blocks).

Actual direct-mask derivative contribution to div F, excluding derivatives of g and J themselves, is exactly
 T_d=Σ_j U_j·∇_j d_j−B Σ_{ij} S_i (∇_i d_j)·J_ij v_j
    =Σ_{i<j} q_ij·[Y_i−Y_j−B J_ij(S_i v_j−S_j v_i)].
Proof: outer uses diagonal translation identity giving pair U_i−U_j. Inner offdiag terms combine with q_ji=−q_ij and J_ji=J_ij^T=J_ij (real radial Hessian sum), giving last term. Inner diagonal translation identity gives pair +B(S_j J_jj v_j−S_i J_ii v_i), accounted in Y. No sign discarded, every cross-period image retained in J and q. This combines the previous separately absolute diagonal and offdiagonal terms at the algebraic level; it does not assert their actual scalar sum is favorable.

## 2. Exact radial incidence and Hessian identity
Let I actual support C_j>0, so every i∈I is raw trace capped A_i≤H. Vectors on I are zero extended outside. Define D_rad mapping v to components sqrt(r_ij,l^-3) u_ij,l·(v_i−v_j) over each unordered distinct-label pair and every period lift. Define L_iso via quadratic form Σ_same edges r^-3 |v_i−v_j|². For actual pair Coulomb Hessian h(r)=r^-3(3uu^T−I), exact quadratic identity on zero-extended v is
 J_I = 3 D_rad^* D_rad − (L_iso)_I.
This uses physical J block diagonal and negative offdiag with full all-lift Hessian; no minimum-image or ideal lattice assumption, no own nonzero derivatives. L_iso≽0, and each endpoint support capped: form bound via |x−y|²≤2|x|²+2|y|² gives 0≤L_iso,I≤2H I. Thus J_I spectrum in [−2H,4H] (also follows −Liso≤J≤2Liso), and crucial signed operator bound
 D_rad^* D_rad ≤ (J_I+2H I)/3.
For signed polynomial main A I−B J_I, with A>0,B≥0, by quadratic form and spectral theorem,
 || D_rad(A I−B J_I)v ||² ≤ Λ_poly ||v||²,
 Λ_poly = max_{−2H≤x≤4H} [(x+2H)/3] (A−Bx)^2.
This does not replace a signed polynomial by sum of absolute terms. In contrast old elementary bound for A alone uses ||D_rad||²≤2H. In illustrative admissible η_p=0,L=2H relation B/A=1/(12H), set y=x/H. Exact cubic (y+2)(1−y/12)^2/3 has sole interior maximum y=8/3 (other derivative root at12 outside), endpoints0 and8/9. Maximum686/729 since (14/9)(7/9)^2=686/729. Thus Λ_poly=(686/729)H A² vs elementary2H A², squared factor343/729, norm factor7√7/27≈.686. This is a real signed spectral gain for the isolated polynomial term, not an assertion actual η or cap realizes it. General exact polynomial maximum from endpoints and stationary x=(A/B−4H)/3 inside interval, with also root x=A/B when inside (minimum zero), B=0 trivial.

## 3. Actual direct signed pair Cauchy for the combined scalar
Recall exact signed integrated pair Γ_pair(r)=P_w'(r)^2/(4L_pair(r)), L_pair=∫μ h_t positive where used, derivative zero if L=0 (contact limits can be used in sup). Let G≥sup over eligible actual incident radii r³ Γ_pair(r), nonnegative. For any vector Z supported on I, using all unordered opposite-label lifts, Σ L_pair ≤ ND_d (own constants can only increase D_d). Pair Cauchy yields
 |Σ_{i<j} q_ij·(Z_i−Z_j)|
 ≤ 2√(ND_d G) ||D_rad Z||.
Thus the signed main Z=(A I−B J_I)v with |α_j|≤qmax C_j, ||Cg||≤2√(LND) has per-particle absolute bound
 C_main,new D = 4 qmax √(L G Λ_poly) D.
Previous A-only crude diagonal bound at same qmax and G is 4 qmax A sqrt(2LH G) D, and discarded other direct terms. This derives a structurally signed operator improvement to ONE part by combining exact pair differences; it is not possible to apply the earlier displayed A-only lower-veto formula directly to this new signed main. In the illustrative η=0 case the above ratio .686 shows why this route is worth investigating. The current actual contact bound restricts G from below, not the signed operator itself.

## 4. Exact remainder decomposition, no dishonest commutation
Actual Y_j in §1 has varying S and α. On support I and projecting all vectors accordingly,
 Y = (A I−B J_I) v + B J_I(1−S)v − B S (J_diag)_I v − B [α,J_I] Sg,
where [α,J_I]=α J_I−J_I α, α and S commute as site scalars. This follows α J Sg=J S v+[α,J]Sg, and adding/subtracting Jv. The commutator has actual offdiag blocks (α_i−α_j)J_ij, no diagonal, no free commutation assumption. Remaining exact direct pair terms in §1 are thus: (1) J_I(1−S)v from varying clipping weights; (2) signed same-site S J_diag v; (3) [α,J_I]Sg from varying cutoff derivative; (4) full signed offdiag −J_ij(S_i v_j−S_j v_i). All actual terms retained. To benefit from polynomial gain must bound or combine these remainders appropriately; triangle weighted covariance or near-shell radial sign of same-lift J_ij u may help (all distinct-image pieces separately retained). Merely ignoring commutator/S defects is invalid; if use crude additive remainder may erase gain. Existing small population bound alone does not give operator norm control since g may concentrate. One possible next route is direct pair-weighted commutator via smooth variation of α(d_i) and integrated gap charge; must derive uniform actual weighted-force estimate, not assume smooth geometry. This exact algebra is source-only and independently reviewable.

For clarity: no physical target, no numerical source evaluation, no claim full C_eff gate or rescue, no extrapolation from constant mask to actual variable masks. The new result is a genuinely sign-sensitive combination of divergence placements and an actual periodic Coulomb identity producing a smaller signed polynomial main in a conditional regime. Current fixed cap/width displayed conservative signed-moment veto remains valid for its old envelope.
