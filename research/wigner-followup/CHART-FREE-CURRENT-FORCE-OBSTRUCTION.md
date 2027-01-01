# Current inward-force sufficient formula remains obstructed after chart-free signed face bound

Source-only analytic diagnostic, 2027-01-01. No catalogue row, numerical parameter sweep, actual force-field evaluation, finite energy claim or physical bound. Uses the new actual chart-free restricted-shell lemma SHA3770004e129b6105e13b99fc63640923bbfae6393c1edd7df3619aede9514681 (and separately reviewed abstract near-face algebra when applicable), and the previous pointwise force sufficient-formula obstruction SHA fca9360944564697669653ecd9a44296ed676939c52affc28d0e7ae4df51a8ae, §4, with signed-field compatibility SHA7c1bdecc703492f1b99138d48ad9d3ee016a096bcc57b3d3c7a26f9865006f91. This tests only the existing proof route with its old saturation/divergence penalty. It does not assert the force field is already compatible with all new geometric terms; granting perfect ideal offshell, smoothness and zero other costs is deliberately optimistic.

## 1. Exact substitution of the new pointwise defect coefficient

The new restricted near-shell estimate is
 Q_sh <= p0(10+12Rε+285ε) mean|b|²
       +(4pmax+p0/2) B² [49 Cλ {Bdeg+(T2+A6)/ε²}+392 S],
where B is uniform field amplitude, p0=a^-3, pmax=p0/(1-ε)^3 only for near-shell, 0<ε<=1/100, Cλ=1+[1+2λ/(1-ε)]², λ=6/5. All degree/radial/angular defect charges and S are nonnegative. The known explicit full directed squared-shortfall bound is S<=2980D. No short/singular off-shell term is assigned pmax.

To fit the old inward-force sufficient formula with residual convention 8pmax B² K D, take any constants K_degval,K_two,K_ang **actually established by the prior lemmas** for Bdeg<=K_degval D, T2<=K_two D, A6<=K_ang D. The direct certified chart-free substitution is
 K_face=(4pmax+p0/2)/(8pmax) [49 Cλ (K_degval+(K_two+K_ang)/ε²)+392*2980]
       =(1/2+p0/(16pmax)) [49 Cλ (...) +392*2980].
Even optimistically setting every other defect constant in this sufficient expression to zero while retaining the published shortfall bound yields
 K_face >= (1/2)*392*2980 = 584080.
This lower bound is on the **chosen certified coefficient of the sufficient inequality**, not on the physical shortfall or the best possible geometric estimate. No attempt is made to optimize ε, since the lower bound is independent of it. The ideal face term approaches the sharp factor5/3, avoiding the old graph-ball or global orientation loss; this does not fix the amplitude-amplified defect term.

## 2. Uniform necessary condition inherited from the old saturation/divergence formula

Grant that the perfect ideal offshell estimate is available and the new shell prefactor is fully acceptable, and ignore all remaining errors, including derivative/IBP costs. The previously established optimistic sufficient formula has
 κ_eff=κ'/(1+C_def), κ'<=1/4, κ'<=τ,
 C_def=4 τ² pmax R_f² H^(-2/3) K_face,
 B_z=(5/2)/(κ_eff R_f² H^(1/3)),
with H>0 the trace/metric floor and R_f the bounded-field radius. Its ideal baseline u<=min(1,T/H) and zero-B coefficient c0 obeys c0²<=κ_eff T/(2π^(3/2)); for H>T use the stronger 81/(8π^(3/2)H) upper from T<9 and κ_eff<=1/4. T is the fixed certified triangular inverse-cube trace from original force proof. At finite r_s its old exact quadratic largest eigenvalue is >=B_z, hence c_cert<=sqrt(r_s) u/(sqrt(pi) B_z). These are the precise optimistic inequalities used in the previous signed-patch diagnostic, not new derivatives on the face selection.

Suppose this sufficient expression attains c*=.35997 at r_s<=75. Then c0>=c*, and using c*>.359, pi>3.14, sqrt(pi)>1.77, T<9 forces κ_eff>3/20. Since κ'<=1/4, C_def<2/3, and τ>=κ'>=κ_eff>3/20. Also H<15: if H<=T this is immediate; otherwise if H>=15 then c0²<=81/(8π^(3/2)*15)<(.359)², a contradiction. Thus H^(2/3)<7 and H^(1/3)<5/2. pmax>=p0=a^-3>1/2. For K_face>0,
 C_def > (9/1400) R_f² K_face.
Combining with C_def<2/3 yields R_f² K_face<2800/27<104. But then
 B_z=(5/2)/(κ_eff R_f² H^(1/3)) > K_face/26
using κ_eff<=1/4 and H^(1/3)<5/2. From c_cert<=sqrt(75)/(sqrt(pi)B_z)<9/(1.77 B_z), the claimed coefficient>=.35997 forces B_z<15, so necessarily K_face<390.

Since 584080>390, the direct global chart-free coefficient is excluded by more than a factor1497, even with zero assigned degree/radial/angle and offshell errors. The old graph-ball coefficient was at least 4.4e18 in its own conservative formula; the new certificate is a substantial structural and numerical improvement, but the remaining inverse-amplitude saturation tradeoff is already fatal at the incidence-only shortfall term. No change of ε or shrinkage of R_f in this same formula cures the contradiction.

## 3. Actual bottleneck and distinct future route

This does NOT show any physical configuration must attain S/D=2980, or that the sharp signed face coefficient fails, or that .35997 is physically impossible. It establishes only that **applying the present global defect conversion to an everywhere bounded field and then paying the existing inverse-amplitude saturation/divergence term** cannot reach that sufficient target. In fact, even replacing the global 2980 by a sharper certified actual/state-weighted ratio c_S with all other defect terms zero, the same necessary condition would require
 196 c_S <390, i.e. c_S<195/98 (~1.99).
This is a useful necessary scale for improvement of this formula, not a proposed physical target or evidence that a uniform c_S at that level exists. Any positive degree/radial/angle charge tightens it further.

The meaningful next approach is therefore not marginal constant improvement or smaller force amplitude in the same formula, but preserving the actual local-amplitude-weighted missing-face/slot charge from the abstract local algebra (the factor |b_i||b_j|, |b_i|²) and exploiting correlation with local curvature/force or modifying the smooth divergence estimate so it no longer incurs the same inverse-amplitude saturation cost. The related independent smooth derivative work is separate and not rederived here. The present diagnostic identifies the minimum bottleneck even under ideal offshell, without a catalogue calculation or a claim of a finite bound.
