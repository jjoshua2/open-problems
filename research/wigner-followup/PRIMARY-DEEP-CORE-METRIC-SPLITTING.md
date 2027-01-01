# Primary large-scale deleted slack gives an exact removable Coulomb core and force-metric energy splitting
Source-only analytic result, 2027-01-01. No catalogue/target evaluation or parameter sweep. This is a distinct quantitative physical input for classical force descent: directly charges the singular deep-core interaction energy, proves a regularized Coulomb model still has the triangular classical lower, and separates the singular force moment with constant exactly 2, rather than using unweighted defect counts. Independent mathematical review required.

## 1. Exact primary source pins and all-large-scale slack

Primary OpenAI/math commit a2bbc6fd79ca59f967fa6599169d1e688ca75185, under lean/OAI/Analysis/Triangular/, refetched exact:
 Basic.lean Git 0aa100fe19f4f25972904eed987233aa10f5199e;
 Construction/ActualInterpolation.lean 16723f4f987b9f47e1342759c759389e1ae01191;
 Construction/Normalization.lean 58632350cf08bd91eba7e1da906180f33f383872;
 Signs/OrdinaryComparison.lean 06ddf057532aaec5c587326d45cacf6b849b500b;
 Signs/DeletedAccuracy.lean a0cf34ad7d0d27042553b04e2410b3dea3fd1d6d;
 Signs/GaussianDeleted.lean 8f4b5933ed8f76682f23e88b1dc3e7f9cdd0ac80;
 Signs/NearSigns.lean 6b991f3cb3e784d6d08e76ea9e7b9e48459cafd3;
 Schwartz/GaussianPair.lean 0ab6c0f49c6d468f5da58416cb836e058d64d693;
 Main.lean 7c673bde297afccf2f246051adc62a0b843eef2c.
Prior independently reviewed moderate-scale squared-shortfall proof SHA7643a8756a77c564de2007f8268bf28c1584a474aa46b9a75642023915ef1d64 with review SHA2bf687a4ce7434ac766c06d7f5162aea7f185fd695a9a24ffc6700219133aaf6. Reuse its exact RIGIDITY.md normalization Git blob3d213c83ec7d72744a53bd8e9632aab6e00c03b5: density-one periodic configuration, a=1/sqrt(b), b=√3/2, D=V/N−w_*, squared radius s=(r/a)^2, nonnegative Gaussian discrepancy l(t), integral l(t)t^-1/2 dt=2a√π D, and l(t) ≥ mean full directed sum of direct Gaussian-minorant gaps, with own nonzero lifts included, origin excluded. This identity includes regular self and Fourier/background convention. Same exact source conditional theorem; no new Lean build.

For every t≥4 take α=bt/π≥1 (4b>π), u=1/z=t−πh, h=17/50, Z=391/1000. Then u>29/10, z>0 and z≤Z by source gaussianZ_bounds. Actual largeGaussianPair uses same normalized actualSchwartz construction for every such α, not an abstract unrelated sharp minorant. With Q=Q(1)>0, exact actual J(s)=actualJ(0,z,hz,hzB,s), GaussianG(s)=Q z exp(u(1−s)). In 0≤s≤1, source NearSigns maps to ordinary left cell n=0,y=0, τ=1−s. The exact OrdinaryComparison near_negative_polynomial and ordinaryOffset_actual, plus DeletedAccuracy (uniform all 0<z≤Z), give deletedSecond(J,1,s)<Q/(2Z), exactly the same strict universal bound previously used only at t∈[4,5]. Source ActualInterpolation actual_interpolation gives J(1)=Q z and J'(1)=−Q. Therefore (including s=1 equality)
  J(s)≤Q z +Q(1−s)+(Q/(2Z))(1−s)^2.
Divide by source normalizingDen=Q z exp(u), multiply exp(−πh s), to obtain
  f_t(a√s) ≤ exp(−u−πh s)[1+u(1−s)+u(1−s)^2/(2Z)]
           ≤ exp(−u)[1+(7/3)u]                              (A)
for 0≤s≤1, since 1+1/(2Z)=891/391<7/3. This is a uniform **additive minorant upper**, not a lower deleted-Gaussian estimate requiring a bounded scale. In particular it controls the entire high-t Gaussian deficit for arbitrarily small nonzero s.

## 2. Exact integrated removable core at radius R=2a/5
For fixed 0<s≤1, integrate nonnegative direct Gaussian gap over t≥4, use (A):
  ∫_4∞ (exp(−ts)−f_t(a√s)) t^-1/2 dt
    ≥ √π/√s −4−I,
where omitted low Gaussian integral ≤∫_0^4 t^-1/2 dt=4 and
  I≤(1/2)∫_4∞ exp(−(t−πh))[1+(7/3)(t−πh)]dt
    =(1/2)e^−u0[1+(7/3)(u0+1)], u0=4−πh>29/10.
The last expression decreases for positive u0 (derivative negative), so I<(101/20)e^(−29/10). Elementary e>8/3 via series, and (8/3)^11>14^4 (exact integer inequality 8^11=8589934592 >14^4·3^11=6805279152), give e^(29/10)>e^(11/4)>14. Hence I<101/280. The total additive constant 4+101/280=1221/280<35/8<(5/2)√π (using √π>7/4).

Set R=2a/5, a fixed fraction, not target optimized. For every pair r<R the integrated direct gap above is ≥a√π(1/r−1/R). For r≥R take zero, using the original global minorant nonnegativity. Thus, summing arbitrary full directed core lifts and using nonnegative Fourier discrepancy and all other scales,
  2a√π D ≥ a√π mean_i Σ_{j off-origin} (1/r_ij−1/R)_+.
As directed pair sum counts each unordered periodic orbit twice with correct self-image convention, define V_cap=Σ_unordered (1/r−1/R)_+, and conclude
  V_cap/N ≤ D.                                             (B)
This is an exact *energy removal* of the short singular Coulomb core, not a count bound and not a multiplicative approximation. It is uniform over period/cell and all source-lift counts. For any fixed distinct periodic configuration the core sums are finite. Nonzero own-image core interactions, if present for very short cells, are constant in position and included with the same half-directed factor. At triangular reference all separations≥a>R so V_cap=0. Hence the globally clipped pair potential min(1/r,1/R), with the original background/regular self and exact short finite-range subtraction, still has rigorous classical lower w_* per particle. We do not assert uniqueness or new quantum lower.

An additional direct singular-force bound follows without changing model. For any fixed ρ<2/5, r≤ρa gives 1/r−1/R ≥ [1−(5/2)ρ]/r. Thus
  mean directed Σ_{r≤ρa} 1/r ≤ 2D/[1−(5/2)ρ].
For example ρ=1/16 gives ≤(64/27)D, ρ=1/32 gives ≤(128/59)D, approaching exact factor2 as ρ→0. For physical force g_close from this literal short interaction subset, weighted Cauchy with q_i≥A_i gives |g_close,i|²/q_i ≤Σ_close r^-1, so same state mean bound. This alone does not bound total |g|²/q without cross terms. The next metric decomposition removes cross-term ambiguity.

## 3. C¹ core split with exactly 2 times its own classical defect

Define fixed finite-range nonnegative subcore
  v_c(r)= (1−r/R)^2/r =1/r−2/R+r/R²  if 0<r<R, 0 otherwise.
It is C¹ at R (both value and derivative zero), and 0≤v_c≤(1/r−1/R)_+. Define V_c=Σ_unordered v_c, V_f=V−V_c, D_c=V_c/N, D_f=V_f/N−w_*. By (B),
  D_c≥0, D_f≥0, D=D_c+D_f.                               (C)
Indeed V_f has rigorous global lower w_* per particle, equal triangular reference since V_c zero there. Its pair potential is 2/R−r/R² inside core, original 1/r outside; radial Hessian zero inside and tangential Hessian −1/(R²r), so **nonpositive** as a matrix inside. Thus singular positive curvature is removed completely from the far problem. At r=R first derivative matches; at r=0 capped far potential is finite Lipschitz with an ordinary concave cusp, not a differentiable radial function at the origin. Actual distinct configurations avoid it; along any line the cusp gives downward derivative jump, compatible with upper semiconcavity. No claim full C².

At each tagged label split physical gradient g=g_c+g_f from this exact short-range potential subtraction. Ignore own-image terms in g_c because each nonzero translate of same label is constant, or include their opposite cancellation. Let
  A_c,i=Σ_{core other-label lifts} r^-3,
  q_c,i=Σ_{core other-label lifts} (1+r/R)^2 r^-3.
Then A_c≤q_c≤4A_c. For each core force contribution |v_c'|=r^-2[1−(r/R)^2], and
  |v_c'|² / [(1+r/R)^2 r^-3] = (1−r/R)^2/r=v_c.
Weighted vector Cauchy therefore gives |g_c,i|²/q_c,i ≤Σ_core v_c, with 0/0 interpreted zero when no core neighbor. Averaging and double counting yields
  mean |g_c|²/q_c ≤2D_c.                                    (D)
This is the sharp algebraic factor2 of the chosen core split, not the previous large-count bound. No constraint on cluster degree.

## 4. Exact split of the actual smooth signed-premium metric

Use the already verified actual local-premium raw architecture SHA7397f243ad2408902e686c08cc177f3827bc93836236d9f667629085d37b70b9 and smooth dominating q SHA1dd408136cc08d2139ef282e01134be3de1c498a0a7ae07fdd91a41006aaea8a reviewed SHA4a3dde98d0fc5f38e456947fb90c84e81f702eb38a44c746f0de5fbb3efcde9d. In its scope d>3a, core never contains own nonzero images. Recall A=A_lift, q=max(H,A,λmax(P_taper)+p0 c/2+4A Φ). Core neighbor implies bad root: within λa, radial far outside good tolerance. Hence Φ=1 there. Also θ=0 in core, so P_taper includes all core tensors P_e=2r^-3 uuᵀ and λmax(P_taper)≥A_c (half its PSD trace). Define q_f=q−q_c. At any root with A_c>0,
  q_f ≥ λmax(P_taper)+p0 c/2+4(A−A_c) ≥ A_c+4A_f≥A
where A_f=A−A_c. At other roots q_c=0, q_f=q≥A. Thus q_f>0 and q_f≥A (including entire lift A, useful for broad descent proofs). If H≤R^-3, then on core roots A_c≥R^-3≥H, so q_f≥H as well; on all others already q≥H. No need differentiate q_c/q_f, which may have a hard transition as r crosses R, since these are pointwise classical metric splits only; the final test field g/q retains original smooth q.

The far signed Hessian is also dominated by q_f: retain identical near-shell good-good face decomposition (core radius far smaller than near shell), same local Γ. For remaining pairs outside the core, use H≤P exactly as raw proof; inside core the far Hessian is nonpositive, so omit its contribution altogether. Thus raw far metric uses P_rem^far (removing core tensors) +Γ. At roots without core q_f=q dominates old full raw metric, hence new. At any root with core, root bad, Γ=0 and λmax(P_rem^far)≤2A_f; q_f≥4A_f dominates it. Therefore for all periodic real vector values b,
  Q_{H_f}(b)≤2 Σ_i q_f,i |b_i|².                           (E)
This is the genuine signed-metric splitting, not merely a scalar energy decomposition. At exact pair crossing r=R use one-sided Hessian away from measure-zero threshold; C¹ potential and segment integration preserve upper bounds. The original total g test field uses q.

Finally weighted Cauchy for g_c+g_f with denominators q_c+q_f=q gives pointwise
  |g|²/q ≤ |g_c|²/q_c + |g_f|²/q_f.
Combining (C),(D), an independent improved force-moment proof for the regularized **far potential** using q_f and its own energy defect D_f, of form mean |g_f|²/q_f≤C_f D_f, immediately gives total mean |g|²/q≤max(2,C_f)D. No cross-term inflation, no need to allocate a global Cauchy ε between short and long components. Thus the deep collision singular sector by itself is *not* an obstacle to the competitive constant, and we may focus on regularized far forces and collective near/far pairs. The earlier uniform random descent can be adapted to this capped far potential but its coarse constant alone would not meet the gate. A new competitive C_f is not established. No actual Θ bound or complete finite quantum result. No catalogue arithmetic or phase claim; independent review required.