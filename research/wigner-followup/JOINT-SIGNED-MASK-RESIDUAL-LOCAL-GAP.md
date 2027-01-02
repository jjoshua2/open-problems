# Wigner joint signed residual blocks with local gap and cutoff support
2027-01-02. New exact algebra/controlled generic scalar improvement after signed pair incidence decomposition993216f4e5c95b4f1a8d7de3ab00d1cf9c9bbde8658f5cce12931fb4dee31828, first-shell source contact38cd6402d03876184c046e0f6d52bc21b7253052413d2827c8d9d8171f6e9b27 and fixed-example old displayed coefficient veto2d3da73daf861f076bca4a6dfe3f79a692d51cabe422d79a6361ad884c5534d2. No target or catalogue. The exact signed main spectral gain remains conditional on controlling residuals. This note combines residual terms before taking norms, then uses actual local direct gap/trace cap instead of one global H. It does not give a full finite materiality coefficient.

## 1. Exact combine variable S, diagonal and commutator residuals
At actual mask support I, C_i=χ(s_i)P_i (P_i product other masks), S_i=C_i⁴, α_i=partial S_i/partial d_i≤0 for decreasing direct scalar cutoff. Set w_i=C_i g_i, q_i=α_i/C_i if C_i>0 and 0 otherwise, then v_i=q_i w_i, Sg=C³ w. This q notation is the scalar cutoff factor, not pair derivative vector; denote pair vector Q_ij=∇_i d_j. Actual signed residual in Y, after subtracting main (A−B J_I)v, was
 B[J_I(1−S)v − S J_diag v − [α,J_I]Sg].
Let residual vector R this bracket without B. Exact block expression on I:
 R_i= J_ii (1−2S_i) q_i w_i + Σ_{j∈I,j≠i} J_ij(q_j−α_i C_j³) w_j.
Indeed offdiag coefficient (1−S_j)q_j−(α_i−α_j)C_j³ =q_j−α_i C_j³ since α_j C_j³=S_j q_j. Both q_j and α_i are nonpositive, so |q_j−α_i C_j³|≤max(|q_j|,|α_i|C_j³), rather than adding unrelated sup terms. Diagonal exact (1−2S_i) can be small in transition. At zero C all terms remain valid by zero extension. No commuting variable S or α with J.

Further combine the actual pair-specific inner term before absolute values. Original full direct scalar is Σ_{i<j} Q_ij·[(A−B J_I)v_i−(A−B J_I)v_j+B(R_i−R_j−J_ij(S_i q_j w_j−S_j q_i w_i))]. For fixed edge i,j, residual vector in brackets has coefficients:
k=i: J_ii(1−2S_i)q_i−J_ij[(1−S_j)q_i−α_j C_i³];
k=j: J_ij[(1−S_i)q_j−α_i C_j³]−J_jj(1−2S_j)q_j;
k other: J_ik(q_k−α_i C_k³)−J_jk(q_k−α_j C_k³)
 = (J_ik−J_jk)(q_k−α_i C_k³)+(α_j−α_i)J_jk C_k³.
This leaves actual Hessian row difference and scalar cutoff variation, not separate worst signed terms. Same-sign scalar subtraction again gives |(1−S_i)q_j−α_i C_j³|≤max((1−S_i)|q_j|,|α_i| C_j³). For a far k lift, align period indices along one chosen actual i,j lift: J_ik−J_jk all-image difference may use ordinary Hessian derivative along segment away from collision. Do not drop cross lifts or assume local commutator zero. This is exact signed pair structure suitable for a future near/far estimate.

## 2. Actual local gap cap, pair common-gap cancellation, and weighted incidence row
Let P_w(r)=∫f_w h_t≥0, pair gap D_ij=Σ_l P_w(r_ij,l)≥0. Local d_i=D_own+Σ_{j≠i}D_ij, own-lift constant same across labels. Thus mutual pair gap contributes equally to d_i,d_j and cancels exactly:
 |d_i−d_j|≤d_i+d_j−2D_ij−2D_own ≤ d_i+d_j−2D_ij.
In close-core pairs where source certified positive per-lift gap lower known, actual mutual gap is charged at BOTH endpoints, so the permitted difference is smaller, not two unrelated d thresholds. Since α(s,P)=−120 χ(s)^3 P^4 s²(1−s)²/Δ, its difference between two endpoints can use local |d_i−d_j| above times fixed derivative Lipschitz in s/Δ and separate |P_i⁴−P_j⁴|. Other masks' variation remains explicit; cannot claim small α difference merely from d. At off-transition boundaries extend α=0 continuously, use global scalar derivative piecewise Lipschitz. Exact same sign bound in §1 remains available even without useful local difference.

Actual filtered trace Y_w,i=T_w+d_i+r_i. By concavity/subadditivity ψ_ε(A_i+S_per)≤Y_w,i, ψ(y)=(y^(-2/3)+ε²)^(-3/2). On support r_i≤r1, and actual Y_w<ψ(H+S_per)<ε^-3 follows previous cap proof. Thus local actual trace upper
 A_i ≤ min(H, ψ^-1(T_w+d_i+r_1)−S_per)
where inverse ψ^-1(Y)=(Y^(-2/3)−ε²)^(-3/2) when argument inside domain; otherwise retain H. This is strictly stronger wherever RHS smaller. For pair b_ij=Σ_l r^-3 use both endpoint actual radius restrictions and traces: b_ij≤min(A_i,A_j,bmax(R(d_i)),bmax(R(d_j))) with previous complete periodic bmax formula. No minimum-image deletion.

Let Γ=actual signed integrated pair P'_w²/(4L_pair), radial incidence D_Γ on each complete unordered opposite-label lift weighted sqrtΓ. Define actual row R_i^Γ=Σ_other lifts Γ(r), bounded A_i G(R(d_i)) where G(R)=sup_{r≥max(R,r*)} r³Γ. For any zero-extended vector Z, ||D_Γ Z||²≤2Σ_{i∈I}R_i^Γ|Z_i|² from squared pair difference. For residual matrix R in §1 define exact nonnegative block norm envelope:
 m_ii=√R_i^Γ · ||J_ii|| · |(1−2S_i)q_i|,
 m_ij=√R_i^Γ · ||J_ij|| · |q_j−α_i C_j³|,
 ||J_ii||≤(A_i+3|Q_i^ang|)/2, ||J_ij||≤2b_ij (actual complex angular sum Q_i^ang). Then row-column Schur gives ||D_Γ R||²≤2 (max row-sum m)(max column-sum m)||w||². Pair Cauchy as prior gives per-particle residual vector cost 4B√(2L rowmax colmax) D. This is an actual local weighted row formula, with d_i,r_i,both endpoint radii, S,q and angular trace; no new global H or population assumption. Treat explicit edge-specific residual jointly as §1 if sharper; the row formula alone does not yet bound that term or perform signed radial cancellations between R and it. Exact actual local force norm still global GN ||w||≤2√(LND), so cannot replace rowmax by mean bad population without new proof.

## 3. Generic rational joint mask bound, plus local trace
For ordinary prior quintic χ=1−10s³+15s⁴−6s⁵, q=−120 χ² P³ s²(1−s)²/Δ. On each rectangle of fixed 200×200 partition of (s,P)∈[0,1]², χ monotone, bound trig s²(1−s)² by point nearest1/2, P by upper endpoint, S between (χ(s_hi)P_lo)^4 and (χ(s_lo)P_hi)^4. Multiply upper of q by upper of |1−2S|, 1−S, S or C. Generic exact rational source signed-mask-combined-residual-scalar.py SHAfa6e23a797a2b3a7bd08be31b9280fb0717ef7856a5bec3f48e5c11301edd3f8 (811B), bounded CPU5 AS128MiB CPU10 timeout20, native0. Rounded-up upper outputs in units 10^-6:
qΔ 3788333 (use prior stronger independent 3750000);
|α|Δ 3195487;
|(1−S)q|Δ 2605657;
|S q|Δ 2298236;
|(1−2S)q|Δ 2037952, peak cell(86,199).
Last compares to old qΔ≤3.75 and even worse separately adding (1−S) and S terms; now actual combined diagonal multiplier≤2.037952. No target or input from actual configuration.

In same fixed generic λ=.01,H14,d0=.1,Δ3,r1=.5,T_w<9, epsilon²=a²λ<7/600, local A_i upper from preceding inverse at s_hi is
 A(s)≤min(H,[ (9.6+3s)^(-2/3)−7/600 ]^(-3/2)).
For each same 200×200 cell, exact lower cube-root and outward upper sqrt on 10^-6 grid gives A(s_hi) upper and (A/H)^(3/2) upper. Since √R_i^Γ ||J_ii||≤2 A_i^(3/2)√G(R_i) (discarding actual anisotropy saving), the **joint local trace plus combined diagonal multiplier** satisfies
 sup (A_i/H)^(3/2) |(1−2S_i)q_i| Δ ≤1.602686.
Independent-to-source generic exact rational code local-gap-combined-diagonal-mask.py SHA29388b23c3a8f479ef76612fa1af9296314a3d80ee1205ef9969f45789549f2b (1037B), bounded CPU5 AS128MiB CPU10 timeout20 native0. Actual output normalized upper ceil 1602686, cell(87,199), local A cap5966493/500000=11.932986. Thus exact coefficient bound for this specific diagonal **residual block only** uses factor1.602686 relative H^(3/2)√G/Δ rather than old3.75 (or sum from independent residuals). Further true G(R_i) and angular Q_i savings not used. This is actual local gap cap geometry for generic parameters, not a claim full C_eff or physical improvement; source signed main still separate, global residue row/edge terms unbounded numerically.

Verdict distinct structural improvement to exact residual blocks, true local cap and quantified conditional generic diagonal scalar envelope. Remaining actual J row difference/edge residual, other-mask variation, global baseline/premium/Fourier/raw-J still need rigorous upper controls. No target arithmetic. Independent review requested.
