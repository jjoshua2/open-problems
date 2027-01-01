# Wigner separated-disk subharmonic tensor tail and signed-patch finite obstruction (source-only)

Independent analytic follow-up to signed-shell patch lemma 83386d8b... and weighted Taylor compatibility 7c1bdecc..., using RIGIDITY Git3d213c83..., FORCE Gite0ee9e7c..., weighted arbitrary-subset trace-tail lemma e7597fe8... independently reviewed267233b2..., and source-only finite obstruction3a6a64f8.... No catalogue target calculation, no record or physical-state inference. Conditional on the same sharp Gaussian comparison.

## 1. Exact directly weighted angular bound on separated far tails (without K_epsilon)

Let 0<σ<1, h=σ a/2. Thin all close labels C_σ having any off-origin image at separation≤σa. Previous explicit close-tag lemma gives p_C≤K_c D with fixed finite K_c from a Gaussian interval J (independent of strict near-regularity tolerance ε). The retained lifts are pairwise separated by >2h: if either retained lift had a closer retained lift, including its own translations, it would have been discarded. Thus radius-h disks around retained lifts disjoint regardless of how numerous discarded labels are.

Fix any tag at origin (whether retained or not), cutoff L>h and unit vector e. For P(x)=2xx^T/|x|^5, define f_e(x)=e^TP(x)e=2cos²θ/r³=(1+cos2θ)r^-3, θ measured from e. Planar polar Laplacian gives Δ f_e = (9+5cos2θ)r^-5≥4r^-5>0 for r>0. Therefore exact disk subharmonic mean inequality f_e(x)≤(πh²)^-1∫_{B(x,h)} f_e(y)dy for |x|≥L>h; no Taylor/gradient estimation necessary. Sum over retained tail lifts, disks disjoint and entirely in {|y|≥L−h}. Since ∫angular 2uu^T dθ=2π I, ∫_{r≥L−h} P(y)dy=2π/(L−h) I. The rank-two tensor bound is pointwise, for every tag and orientation simultaneously:

P_tail,retained(L) ≼ C_L I,   C_L=2/[h²(L−h)].

The proof is by each e, not an exchange of eigenvector/expectation. Infinite disks/tails converge separately because exponent3>dimension2, monotone integral. Own-image tail can be included for safe upper and omitted for physical P.

## 2. Removed close-label tail influence is linear D by reversed incidence

Let T_i^C(L) be the scalar inverse-cube tail of neighbors with label in C_σ and r≥L. Periodic label/image incidence reverses exactly (including multiplicities), hence overline T_i^C equals N^-1 sum over close labels j of their full scalar inverse-cube tail at r≥L, if own images included on both sides (safe upper for actual off-label quantities). Let U=(a/L)^2, g=∫0^1√u e^-u du≥2/(3e)>0, b=1/(a³g). For each r≥L,

r^-3 ≤ b ∫0^U √t e^(-t r²/a²)dt,

by Gaussian substitution up to (r/L)^2≥1. Weighted arbitrary-subset comparison on same fixed C_σ set gives

overline T_i^C ≤ p_C M_U + α_U D + β_U√(p_C D) ≤ K_bad D,

M_U=b(8√U+2√π U),
α_U=3(2a√π) b U,
β_U²=2(2a√π)b²[(2/5)U^(5/2)+(8/3)U^(3/2)+√π U²],
K_bad=K_c M_U+α_U+β_U√K_c.

These follow from m(t)≤4/t+2√π/√t and the previous exact weighted subsetting (f=b√t 1_[0,U]). No uniform bound on discarded-label cluster size or high-t integration. All sums nonnegative/absolutely convergent for finite distinct configurations. As λmax(P_tail,C)≤2 T_i^C, for every configuration

overline[(λmax(P_tail,all(L))−C_L)_+] ≤ 2 K_bad D.

Also for any fixed positive slack s, fraction of labels with λmax(P_tail)>C_L+s ≤2K_bad D/s. All survive state expectation. This is directly angular weighted far-tail control with only fixed σ close-defect coefficient, no K_epsilon and no need to identify directions of retained sites.

As L→∞, C_L≈2/(h² L), whereas isotropic density-one radial continuum tail is 2π/L, so density inflation factor→1/(πh²)=4/(πσ²a²) (about 1.10 as σ→1; no exact density model assumed). This is useful genuinely far from origin. It cannot control the entire off-nearest-shell tail at L≤(1+2ε)a: since h≤a/2 and h²(L−h) is increasing in h up to 2L/3, C_L≥16 a^-3/(1+4ε)>11 for ε≤.001 (a^-3>3/4), exceeding T<9 even before adding the signed patch scalar. Hence intermediate shells require a new local angular argument, not simply enlarging close-tag cutoffs. For illustrative fixed non-target σ=4/5,L=4a, exact C_L=(125/36)a^-3. No physical parameter sweep.

## 3. Exact occupied-annulus subtraction: concrete next path for intermediate shells

The retained tail disks are disjoint also from every retained inner disk. Thus the same subharmonic proof strengthens to

P_tail,retained(L) ≼ C_L I − (πh²)^-1 Σ_{retained r<L} ∫_{B(x,h)∩{|y|≥L−h}} P(y)dy.

All removed contributions PSD and pairwise disjoint; this is a true Loewner subtraction, not scalar entrywise replacement. For a retained inner neighbor with r∈[L−h,L), outward subdisk of radius h/2 centered at (r+h/2)u lies inside its original disk and in the exterior annulus (minimum radius r). On it |y|≤L+h, so its contribution divided by πh² is at least

[(r+h/2)²/(2(L+h)^5)] uu^T + [h²/(32(L+h)^5)] I.

Derive by integrating 2yy^T/(L+h)^5, disk second moment π(h/2)^4 I/4. This exact subtraction gives an explicit lower benefit from actual occupied intermediate annular sites; if a future rotation-free positive triangle/Gaussian row proof controls the weighted sum of their uu^T without huge K_epsilon, the tail cap could be improved at finite cutoff. This is the promising next path; no such directional occupancy theorem proved here. Mere packing alone does not fix the off-nearest shell cap.

## 4. Ideal signed-patch coefficient and unavoidable present defect/z² tradeoff

Use previous signed-patch compatible (smooth weighted shell) force metric q0=max(H,A,λmax P_off+p0 c_patch/2), where c_patch<12. On exactly triangular isotropic reference, P_off=(T−6p0)I, hence λmax P_off+p0 c_patch/2<T, so q0=max(H,T); choose H=T. The ideal zero-defect/no-penalty limit κ′→1/4 yields coefficient √T/(2√2 π^(3/4))>0.442 by earlier certified T lower. Thus the metric avoids the previous intrinsic 4/3 ideal anisotropy ceiling on the reference, and has headroom over supplied .35997. No claim of actual finite baseline uniform closeness.

However the currently proved signed patch defect cost C_def=4τ² pmax R_f² H^-2/3 K_deg modifies descent to κ_eff=κ′/(1+C_def), where κ′≤1/4 and κ′≤τ, and z² estimate scales as D/(κ_eff R_f² H^(1/3)). Consider only this sufficient force-field formula, optimistically granting perfect off-shell angular control and no other costs. Its baseline u≤min(1,T/H), so its zero-B ideal c0²≤κ_eff T/(2π^(3/2)). If certificate coefficient≥c*=.35997 for r_s≤75, then c0≥c*, giving κ_eff>3/20 from π>3.14, √π>1.77, T<9, c*>.359. Consequently C_def<2/3, τ>3/20. Also H<15: for H≤T<9 trivial; if H>T then c0²≤κ_eff T²/(2π^(3/2)H)≤81/(8π^(3/2)H), use same bounds. pmax≥p0=a^-3>1/2, H^(2/3)<7. Hence

C_def > 4(3/20)^2 (1/2)(1/7) R_f² K_deg = (9/1400)R_f²K_deg,

so R_f²K_deg<2800/27<104. But existing divergence saturation penalty has coefficient B_z=(5/2)/(κ_eff R_f² H^(1/3))>K_deg/26, since κ_eff≤1/4 and H^(1/3)<5/2. Even granting every angular/trace penalty zero, exact quadratic largest eigenvalue≥B_z means finite coefficient c_cert≤√r_s u/(√π B_z)<9/(1.77 B_z). Reaching .35997 would require B_z<15, hence K_deg<390. The actual K_deg coefficient in the proved patch lemma is ≥K_epsilon (all positive factors larger than1); K_epsilon=440√(T_scale+1)10^4 ε^-4 exp(6(T_scale+1)) for T_scale=log(100/ε), ε≤.001, already >4.4×10^18 even dropping exponential. Contradiction by many orders. This is parameter-uniform obstruction to the *current large-defect-count patch sufficient formula*, not a bound on true Hamiltonian or on different localization/form inequalities. It explains why merely choosing smaller R_f to suppress the defect is not a remedy: it explodes z² coefficient.

Thus genuine next bottleneck is a defect-*weighted* signed-shell transfer that controls the actual loss by local Gaussian slack rather than uniform bad-count K_epsilon, or a different force field avoiding this inverse-amplitude tradeoff. The subharmonic retained-disk far-tail lemma above is a distinct small angular-control tool without K_epsilon and the annulus subtraction offers intermediate-shell direction. Need prove useful occupancy/angular weighted inequality and a new descent/divergence arrangement before any finite test. No phase, long-range order, or finite record claim; independent review required.
