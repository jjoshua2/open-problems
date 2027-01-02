# Complete local edge-Schur envelope for full signed direct-mask divergence
2027-01-02. Target-free exact direct-mask-only estimate building on signed pair decomposition 993216f4e5c95b4f1a8d7de3ab00d1cf9c9bbde8658f5cce12931fb4dee31828, actual local cap and residual 3038bfe49ab16b7d111abfb3243caefc809b8dcfe50aca7ae1127ae54453d6b7, far-row and same-lift endpoint cancellation 6c2a1ebecbd9e627214d3122f84b16ba8c3902627e7c4afcc384798155996512, and exact planar Hessian paired norms 1977b746e8c2410d670e6a2d7478c117d455c7668c738705bc307f5af6af517a. This is a complete pointwise bound on the one direct mask contribution, not a uniform numeric coefficient for all terms in Wigner proof.

1. Use the full exact edge row rather than spectral-main-plus-residual. For each unordered distinct-label physical lift e=(i,j,ℓ), distance d and radial direction u, b_e=d^-3, denote actual block matrix K_e acting on w=Cg such that T_d=Σ_e P'_w(d) u·K_e w. The source pair bracket Y_i−Y_j−B J_ij(S_i v_j−S_j v_i) defines K_e exactly. α=-a≤0, q=-p≤0, p=0 outside C>0, S=C⁴. Both out implies zero. For internal edge, exact endpoint blocks before radial contraction are
 K_ei=Aq_i I−2B S_i J_ii q_i+B J_ij(S_j q_i+α_j C_i³);
 K_ej=−Aq_j I+2B S_j J_jj q_j−B J_ij(S_i q_j+α_i C_j³).
 Exact third-site block of the FULL bracket is
 K_ek=−B(α_i J_ik−α_j J_jk) C_k³
 =−B[(α_i+α_j)(J_ik−J_jk)/2+(α_i−α_j)(J_ik+J_jk)/2] C_k³.
Unlike the residual-only form it contains no third-site q_k; the latter entered only via the spectral polynomial split. Here we do not use or count that split at all.

2. Let h_e=b_e(3uu^T−I) be selected lift. Assume A≥6BH, same conditional admissible region as prior (A>0,B≥0, all supported A_i≤H). Define a nonnegative scalar edge block envelope c_e,k for the projected 1×2 row u^T K_ek. For internal edges use
 c_e,i = max([A−2B b_e(2S_i+S_j)]p_i, 2B b_e a_j C_i³)
  +2B S_i p_i ||J_ii−h_e||
  +B(S_j p_i+a_j C_i³)||J_ij+h_e||,
 and c_e,j symmetric. This follows from selected lift opposing signs, then triangle only for residual images/neighbors. Since J_ii includes +h_e and J_ij includes −h_e, subtracting these matrices retains all remaining lifts; one can bound ||J_ii−h_e||≤2(A_i−b_e), ||J_ij+h_e||≤2(b_ij−b_e) using actual local scalar mass. Here A_i=Σ_{other labels,lifts} r^-3, b_ij=Σ_lifts r^-3. Exact anisotropic Hessian block norms may instead be retained; no self nonconstant derivative.
 For k in support other than endpoints, use
 c_e,k = (B/2) C_k³ [(a_i+a_j) D_e,k+|a_i−a_j| S_e,k],
 where D_e,k and S_e,k are sums of the exact aligned per-image planar difference and sum norms of prior paired-norm lemma. For far pairs D may use the minimum with gradient estimate. All third-site aligned masses sum over k to ≤A_i+A_j−2b_ij. Variation uses exact actual masks or mutual-gap bound from prior note.
 For a crossing edge i supported, j outside, K_e has endpoint i full selected-lift formula with zero j scalars, so c_e,i=(A−4B b_e S_i)p_i+2B S_i p_i ||J_ii−h_e||, no j block. Third k supported other than i has c_e,k=B a_i C_k³ ||J_ik||. This is one-sided and never uses outside row cap or Hessian difference. Orientation reversal of crossing pair changes row sign only. Two outside all c=0.
 All c are actual local edge/column quantities; they include complete Coulomb data, not a selected nearest-image approximation.

3. Complete weighted edge Schur bound. Let Γ_e=P'_w(d)^2/(4L_pair(d)), with derivative zero when L=0, Γ may be defined by continuous upper limit at contacts. All rows with actual P'_w=0 can be omitted (safe). Define R=max_e Σ_{k∈I} c_e,k, C=max_{k∈I} Σ_e Γ_e c_e,k. Empty rows/columns contribute zero. For actual w, Cauchy at each edge gives
 |u·K_e w|²≤(Σ_k c_e,k)(Σ_k c_e,k |w_k|²).
 Multiply Γ_e and sum all edges to obtain Σ_e Γ_e |u·K_e w|²≤R C ||w||². For countably infinite periodic lifts first sum finite partial sets; R,C bounded by trace caps and Γ_e≤G r^-3 on active incident radii, so pass by monotone convergence. Pair gap positivity gives Σ_e L_pair≤ND_d and force norm ||w||²≤4LND. Hence
 |T_d|≤2 sqrt(ND_d) sqrt(R C) ||w|| ≤4 N sqrt(L R C) sqrt(D_d D) ≤4 N sqrt(L R C) D
 when D_d≤D. This yields a complete, exact local per-particle coefficient 4 sqrt(L R C) for direct-mask divergence only.

4. Finite and local column structure. For e internal define M_ik=b_ik, M_jk=b_jk. From D_e,k,S_e,k≤2(M_ik+M_jk), p_i,a_i≤qmax, c_third≤2B qmax(M_ik+M_jk) (a_i+a_j+|a_i−a_j|=2 max(a_i,a_j)). Then for fixed k, internal weighted column sum of these crude third blocks is at most 2B qmax Σ_{i∈I,i≠k} b_ik R_i^Γ, where R_i^Γ is full incident weighted row Σ_{other labels/lifts} Γ(r). Crossing third blocks same crude form separately, but **combined** internal and crossing use disjoint incident edge sets of each i, so the same bound 2B qmax Σ_i b_ik R_i^Γ holds for all third-site columns without double counting. This retains local R_i^Γ≤A_i G(R(d_i)); finite by A_k,H. Endpoint costs c_e,k occur only on edges incident to k; weighted column is exact sum across those lifts, bounded by local weighted row times max local endpoint cost. Row bound similarly uses actual A_i−b_e, b_ij−b_e, and third mass A_i+A_j−2b_ij (crossing just A_i). The exact c above can be sharper than this finiteness proof: true pair/angle and mask differences can be inserted before any row/column sup. No bad population averaging, no unproved force localization. On the other hand without a quantitative uniform estimate for the local R C product or source-dependent mask/angle distribution, this formula does not establish materiality. Other mask derivative components, raw J derivatives, reciprocal and premium terms remain separate. No target, no catalogue calculation or cutoff fitting.
