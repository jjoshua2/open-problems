# Signed direct-mask third-site row difference and same-lift endpoint cancellation
2027-01-02. Target-free algebra supplement to signed incidence proof 993216f4e5c95b4f1a8d7de3ab00d1cf9c9bbde8658f5cce12931fb4dee31828 and joint residual proof 3038bfe49ab16b7d111abfb3243caefc809b8dcfe50aca7ae1127ae54453d6b7. No actual finite coefficient claimed.

## 1. Internal-edge versus support-crossing correction
Let I={C_i>0}, S=C^4, w=Cg, q=α/C≤0 extended by zero, α=partial S/partial d≤0. For T_d direct-mask contribution use the exact prior pair expression with residual R=J_I(1−S)v−S Jdiag v−[α,J_I]Sg, v=qw. The third-site and endpoint block expansions in the prior note apply when both incident labels i,j belong to I. For a crossing pair i∈I,j∉I, zero extension makes R_j=0 exactly and the explicit inner term −Jij(S_i v_j−S_j v_i)=0. It is invalid to use an uncapped J_jk in a fictitious difference across a crossing edge. Crossing edges must be kept with their one-sided residual and can be charged only from the supported endpoint. Two outside labels contribute zero. All sums below remain all-lift, unordered distinct label i,j, with own-label images as constants.

## 2. Symmetric signed far-third block
For internal i,j and a third active label k, the exact previous block is
 J_ik(q_k−α_i C_k^3)−J_jk(q_k−α_j C_k^3)
 = (J_ik−J_jk)[q_k−(α_i+α_j)C_k^3/2] + (α_j−α_i)(J_ik+J_jk)C_k^3/2.
This identity is symmetric under exchanging i,j (both terms reverse sign). Both q_k and (α_i+α_j)C_k^3/2 are nonpositive, so first scalar magnitude is at most their maximum, not their sum. The second is actual mask variation, not two separately bounded masks.

Fix one physical lifted incident edge displacement δ=x_i−x_j+ℓ, d=|δ|>0. For a third label k align its entire image family so for each ℓ' the vectors r_i=x_i−x_k+ℓ' and r_j=x_j−x_k+ℓ'−ℓ satisfy r_i−r_j=δ. This is a bijective period-index reindexing, and J_ik−J_jk=−Σ_{ℓ'}[h(r_i)−h(r_j)] with h(r)=|r|^-3(3uu^T−I). No choice of minimum image and no cross-lift deletion. Near and far split separately for each actual δ.

Sharp differential norm bound: with radial basis (u,u_perp), unit differentiation direction v=(a,b), |r|^4 Dh(r)[v]=[[−6a,3b],[3b,3a]]. Its norm is (3|a|+sqrt(81a²+36b²))/2 ≤6 since a²+b²=1. Also |u_edge^T Dh[u_edge]|² |r|^8=9(1−2a²+5a^4)≤36, where a=u_edge·u. Thus both full matrix and radial contraction have the bound 6|δ|/|r|^4. For r_min=min(|r_i|,|r_j|), any linear segment point r(t)=(1−t)r_j+t r_i has |r(t)|²=(1−t)|r_j|²+t|r_i|²−t(1−t)d²≥r_min²−d²/4. A far pair is r_min≥κd with κ>1/2 (can choose κ≥4). Therefore
 ||h(r_i)−h(r_j)||≤6d/(r_min²−d²/4)^2.
 Since r_max≤r_min+d, relative to paired inverse-cube mass this is at most c_κ (|r_i|^-3+|r_j|^-3), where
 c_κ=min(2, [6/κ](1−1/(4κ²))^-2/[1+(1+1/κ)^-3]).
Here 2 also always applies by triangle. For κ=4, c_4=(3/2)(64/63)^2/(1+64/125)=768000/750141<103/100. For κ growing, c_κ tends to 0. Near pairs use only the exact self-consistent bound 2 paired mass unless another geometric cancellation is proved. Hence if M_near^(ij,k) and M_far^(ij,k) are the two aligned sums of |r_i|^-3+|r_j|^-3,
 ||J_ik−J_jk||≤2 M_near+c_κ M_far;
 ||J_ik+J_jk||≤2(M_near+M_far).
These use all lifts; summing over third k yields at most A_i+A_j−2b_ij for M_near+M_far (or less if k restricted to active). Thus close mutual b_ij removes third-site budget at BOTH endpoints. Actual bound for third block magnitude is
 [2M_near+c_κ M_far] max(|q_k|,(|α_i|+|α_j|) C_k³/2)
 + (M_near+M_far)|α_i−α_j| C_k³.
No far/near distribution claimed without local geometry; a near-third term may remain large. The exact pairwise gain on far terms is structural, not a new global coefficient.

## 3. Same-lift radial endpoint sign, combining with the A term before absolute values
This is separate from the spectral main/residual split: do not count both ways. In the **full** T_d expression (not R alone), let j be the other label and h_e be the Hessian of the selected physical edge e, b_e=d^-3, u_e=δ/d. J_ii contains +h_e and J_ij contains −h_e; J_jj has +h_e and reverse −h_e. For the coefficient of w_i in the full edge bracket, the bare A term and this one selected lift's J contributions are exactly
 A q_i I − B h_e [(2S_i+S_j)q_i+α_j C_i³].
Indeed the full edge bracket comes from U_i−U_j−B(S_i J_ii v_i−S_j J_jj v_j)−B J_ij(S_i v_j−S_j v_i). Collecting its w_i terms yields A q_i I−2B S_i J_ii q_i+B J_ij(S_j q_i+α_j C_i³). Insert the selected h_e signs. For w_j the symmetric expression occurs with opposite overall sign. This also holds for crossing edges by setting S_j=C_j=α_j=q_j=0, so one-sided diagonal term remains with exact coefficient A−4B b_e S_i. No assumption about outside cap is needed for the i endpoint.
Radially u_e^T h_e=2 b_e u_e^T, so the exact selected endpoint scalar coefficient on u_e·w_i is
 −[A−2B b_e(2S_i+S_j)]p_i+2B b_e a_j C_i³,
 p_i=−q_i≥0, a_j=−α_j≥0.
When A≥6BH (B≥0, H caps active endpoint trace), its two displayed terms have opposite signs. Thus its absolute value is at most max([A−2B b_e(2S_i+S_j)]p_i, 2B b_e a_j C_i³), not the sum. In the illustrative B/A=1/(12H) of prior spectral note the condition is strict. The first entry reduces the bare A contribution at strongly masked, heavily incident pairs. The same-lift selected J contribution is consumed once per physical lifted edge in this alternative full expression. Other images in J_ii/J_ij, all other neighbors and third-site terms are not discarded. A bound by A p_i remains possible if separately 2B b_e a_j C_i³≤A p_i, but **not** unconditional: p_i may vanish although a_j>0. Do not assert full scalar nonpositivity or substitute p_i=0 magically. This gives sign cancellation exactly where the problematic inner/diagonal terms share the radial lift.

## 4. Local mask differences with mutual-gap subtraction
Let χ(s)=1−10s³+15s⁴−6s⁵ on [0,1] with constant extension, C=χP and s=(d_local−d0)/Δ, α=−f(s)P⁴/Δ with f=120χ³ s²(1−s)² on transition, zero outside. Let M_f=max f, L_f=max |f'|, with explicit M_f≤15/2 and L_f≤1059/16=66.1875: |χ'|=30s²(1−s)², s²(1−s)²≤1/16, |(s²(1−s)²)'|≤1/5 (symmetric cubic maximum √3/9<1/5), hence |f'|≤10800/256+24=1059/16. Zero continuation is Lipschitz since f(0)=f(1)=0. Sharper exact interval maxima are possible and the prior independent 3.195487 upper applies to f(s)P⁴.
 Exact joint α difference, by splitting product,
 |α_i−α_j|≤ (L_f/Δ²)|d_i−d_j| min(P_i⁴,P_j⁴) + (M_f/Δ)|P_i⁴−P_j⁴|.
To prove the minimum coefficient, expand using the smaller P⁴ in the d-difference term; the other signed factor multiplies the P difference. Also trivial same-sign |α_i−α_j|≤max(|α_i|,|α_j|), take min of valid bounds.
 The mutual positive gap D_ij=Σ_ℓ P_w(|r_i−r_j+ℓ|) appears with identical coefficient in d_i and d_j, so |d_i−d_j|≤d_i+d_j−2D_ij−2D_own. This is stronger for close incident edges with substantial mutual gap, and does not require artificial independent d maxima.
 If P_i is product of other scalar masks P_i=Π_l H_l(z_{l,i})∈[0,1], then |P_i⁴−P_j⁴| ≤Σ_l |H_l(z_{l,i})⁴−H_l(z_{l,j})⁴| by telescoping. Each Lipschitz bound can use its actual z difference; when that scalar is a common nonnegative pair sum, its shared mutual gap cancels the same way. For the reciprocal row scalar that is not a pair sum with nonnegative coefficients, mutual-gap cancellation is not asserted: require source-specific Fourier variation bound or retain exact trivial 1. This limitation is essential. No use of population average to bound an arbitrary weighted force.

Verdict: exact complementary mechanisms, not a completed finite correction. Far-third differences gain a decaying relative mass factor and both-end mutual-pair subtraction; direct full same-lift endpoint contributions have an opposing-sign max under explicit A≥6BH. Near-third pairs, cross-support one-sided blocks, cross images outside selected edge, and other-mask reciprocal variation remain separate. To turn either route into one final bound requires a single complete Cauchy/Schur estimate respecting actual row weights without double counting spectral main and direct endpoint cancellation. No catalogue, target or parameter retuning.
