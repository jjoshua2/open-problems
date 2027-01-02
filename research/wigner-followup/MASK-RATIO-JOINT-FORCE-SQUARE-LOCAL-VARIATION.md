# Wigner masked-Hessian ratio commutator: local weighted variation and signed joint force-square identity
2027-01-02. Target-free follow-up to independently reviewed weighted spectral main 358e46913d110cda03d86d15b4ea81ba6446ce0dc7f37c10722563bb9b17ba35 (parent published b02f9b70). No catalogue, target force/energy, parameter optimization or finite coefficient. This is an exact joint commutator-square decomposition and local state-weighted bound, rather than another independent maximum of every term.

## 1. Exact anti-symmetry and local variation energy
On support I=C_i>0 use M=C², K=M J_I M, Kdiag=M Jdiag M, T=K+Kdiag, z=M g=Cw with w=Cg, ρ=α/M≤0, v=ρ z. All site scalars are zero-extended outside. Prior exact Y=(A−BT)v−B[ρ,K]z. Since Kdiag commutes with ρ, put E=[ρ,T]=[ρ,K], real skew-symmetric (E^T=−E). Also Y=ρ(A−BT)z exactly; this is not a commutation approximation. Define P=A I−BT.

For distinct supported i,j actual complete all-lift mass b_ij=Σ_l r_ij,l^-3. Define symmetric weights ω_ij=M_i M_j b_ij≥0, ω_ii=0, and local ratio-variation row V_i=Σ_{j∈I} ω_ij (ρ_i−ρ_j)^2. Outside no contribution (M=0), so no outside cap is used. Since ||J_ij||≤2 b_ij,
 |(E z)_i|≤2 Σ_j ω_ij |ρ_i−ρ_j| |z_j|.
Cauchy on this ACTUAL row yields
 ||E z||² ≤ 4 Σ_i V_i Σ_j ω_ij |z_j|² =: E2_local =4 Σ_j |z_j|² Σ_i ω_ij V_i.
This is a state/force-weighted variation quantity, not bound by population or global mask maximum. It includes both endpoint mask suppression M_i M_j and z_j=C_j w_j; when local ratio constant, contribution exactly zero. Finiteness follows from row b≤H on support and bounded ratio, but no universal smallness asserted.

The signed cross term has a stronger **second-order** identity:
 <v,E z> = (1/2)<z,[ρ,[ρ,T]]z>
 = −Σ_{i<j,l} (ρ_i−ρ_j)^2 M_i M_j r^-3 [3 (u_l·z_i)(u_l·z_j)− z_i·z_j].
Proof symmetrize <z,ρ E z>; (ρ E)^T=−Eρ, hence symmetric part [ρ,E]/2. Diagonal blocks vanish; T_ij=−M_i M_j Σ h_l with h_l=r^-3(3uu^T−I). Both orientations equal, accounting for the 1/2. This is exact signed radial/tangential pair geometry, all lifts. Since |z_i^T h_l z_j|≤2r^-3|z_i||z_j|, 
 |<v,E z>|≤Σ_i V_i |z_i|²=: Vz.
Useful sharper option is to retain pair signed products before triangle; neither orientation nor actual mutual mask differences are assumed random. In particular the leading Av cross does not require an O(|Δρ|) amplitude bound.

For the actual quintic ρ=−f(s)P_other²/Δ, f(s)=120χ(s)s²(1−s)² on [0,1], zero outside. With f_max≤15/2 and f Lipschitz ≤609/16: |χ'|=30s²(1−s)² gives derivative bound 3600/256+24=609/16, using |(s²(1−s)²)'|≤1/5. Thus
 |ρ_i−ρ_j| ≤ (609/16Δ²)|d_i−d_j| min(P_other,i²,P_other,j²)
                  +(15/2Δ)|P_other,i²−P_other,j²|.
Proof split product with smaller factor for f difference. Also same-sign bound max(|ρ_i|,|ρ_j|). Use d difference mutual gap subtraction and reciprocal r_i=Y_i−T_w−d_i paired difference from prior weighted planar note; other factors telescope without claiming uniform overlap. In V_i, even ordinary row bound thus carries squared actual ratio difference and two actual masks, unlike global commutator max. To get a small numerical Vz/E2 bound still requires source geometry and force correlation; near equality of d alone is insufficient if other masks differ.

## 2. Joint force-square identity: remove the independent positive E-square loss
For ordinary Euclidean inner product, exact Y=P v−B E z. Expand square, then use T v=ρ Tz−E z:
 ||Y||² = ||P v||² −2AB<v,E z> +2B²<ρ Tz,E z> − B²||E z||².
The E-square has **negative** sign after joint combination. For any real λ,
 ||Y||² = ||P v||² −2B(A−Bλ)<v,E z> +B² ||ρ(T−λ)z||²
             −B²||E z−ρ(T−λ)z||².
This is an exact square completion, not an inequality from independent maxima. In particular
 ||Y||² ≤||P v||²+2B |A−Bλ| Vz+B² ||ρ(T−λ)z||².
The spectral variance-like term is an actual state force quantity; pick λ mathematically as the weighted least-squares mean <ρ z,ρ Tz>/||ρ z||² when v≠0, or any chosen λ. This is not choosing a physical target parameter: identity holds every λ pointwise. If z is T-eigenvector at λ, variance is zero and only squared ratio-difference correction remains. Without spectral concentration it need not be small, and no such concentration asserted by current proof. The exact negative completed square may itself be retained if advantageous. No use of population average to bound a force-weighted positive term.

## 3. Weighted radial Gram version and state-specific spectral defect
Let κ=2H+H_- from prior, G=T+κ I≽0. Exact weighted incidence (D M)*(D M)≤G/3. For ||x||_G²=<x,Gx>, P commutes G, so the identical expansion applies:
 ||Y||_G²=||P v||_G²−2B(A−Bλ)<v,G E z>+B²||ρ(T−λ)z||_G²−B²||E z−ρ(T−λ)z||_G².
Moreover exact
 <v,G E z>=(λ+κ)<v,E z>+<ρ(T−λ)z,E z>−||E z||²,
 using T v=ρ Tz−E z and symmetry. Thus with Wλ=||ρ(T−λ)z||², one valid state-specific upper is
 ||D M Y||² ≤(1/3){ ||P v||_G²
 +2B |A−Bλ| [ |λ+κ| Vz + sqrt(Wλ E2_local)+E2_local ]
 +B²||ρ(T−λ)z||_G² }.
Here ||P v||_G²/3≤Λ_T||v||² with prior signed polynomial Λ_T; one can instead keep exact polynomial value. This avoids the full unsquared ratio commutator triangle; both E2_local and Vz carry actual squared ratio differences. Also a sharper signed version can retain the exact displayed cross and negative square. Note G only semidefinite; no unjustified G^-1 or positive lower spectral gap. In ideal ratio-constant case E=0 and exact expansion recovers pure polynomial (do NOT add Wλ from relaxed bound artificially when exact cancellation known). If z spectrally concentrated but ratios vary, local E2 and Vz are the missing quantitative terms. Need actual source/force estimates for them. The separate unweighted D(I−M)Y remainder from prior weighted spectral note remains; cannot replace D by D M on full Y for free.

## 4. Edge orientation and no unsupported sign
Actual direct-mask divergence includes the separate inner edge row −B J_ij(S_i v_j−S_j v_i). Weighted ratio algebra above concerns Y only. The selected same-lift radial part from prior note is −2B b_e Sbar u·(v_i−v_j)+B b_e(S_i−S_j)u·(v_i+v_j). Its first piece has a favorable local sign multiplier but cross with D Y uses actual noncommuting weighted edge matrices. Exact signed Gram can be written with nonnegative W_e=b_e Sbar:
 ||D Y−2B W Dv||²=||D Y||²−4B<D Y,W Dv>+4B²||W Dv||²,
 where D edges have sqrt(b_e) radial factors. No general sign for cross <D Y,W Dv> from W≥0 alone. For arbitrary real vectors it can be either sign even if two factors individually PSD; no unproved eigenbasis locality. One possible route is use exact edge angle/pair weighted orientation jointly with defect Vz and spectral variance, or prove commutators of D*W D and T controlled by the actual local support. This note does not derive that. Other images in J_ij, variable S edge sum and remaining direct/Fourier/raw-J/premium terms are still separate. Thus this is a new exact joint identity and conditional state-weighted estimate, no completed uniform C_eff and no materiality claim.
