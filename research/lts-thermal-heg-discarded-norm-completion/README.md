# Thermal uniform electron gas r_s=2, T=T_F: retained discarded-norm contraction and retune

Candidate pending independent review, no branch or PR edit. Proposed **−0.81741107 ≤ f ≤ −0.6955687 Ha/e**, balanced canonical thermodynamic limit. Existing #348678 at be95db928bde303883af5db1624bc6e29dbd55bc lower −.820293, upper −.6955687; credited green87945 #371637 at 0bca94b2c0a07da5d058b56986db9cd55e945860 lower −.81824055 and allowance upper −.5306. Independently cold reproduced credited source −.818240546113143853795... in100.58s, audit a75628ef10cb3953d24e8883917fa3446736ae44. At identical eight parameters new discarded-norm completion exact −.818233802473252469912... in91.44s (outward −.81823381; 6.74µHa/e gain), isolating new structural improvement. Selected retune exact −.817411067500224734226075... in78.825s (outward −.81741107; +.00082948 vs #371637 and +.00288193 vs #348678). All 2GiB virtual memory guarded. The unchanged upper is previous exact independently audited source of #348678, no change to its calculation. No accepted result, solution to1% target, or phase claim. Credits green87945 #371637, detochenko #351723, prior jjoshua2 #348678, moussan #357520, chelindos-eng #370239, Apache-2.0. The full credited Theorem A proof/README and verifier included; underlying upper proof and independent audit archived dff93f3f2e2de4e85d36110e169522f87904c468/research/lts-thermal-heg-direct-entropy-perspective.

## New exact discarded-norm deficits (finite volume)
Use precisely credited graph notation A=U2 H U1, H real even heat multiplier, U_i=exp(i φ_i/2), f=H²/(1+H²), S=H/(1+H²), R²=U2(1+H²)^−1U2*, J²=U1(1+H²)^−1U1*. D=J(A*−bar A*)R, Q=D*D, rank tail at d by replacing H by H_h (high |k|>d), unchanged R,J. Define F_h=f 1_high and K_h real even convolution kernel. Then
||J A_h* R||²_HS = Tr(A_h*R² A_h J²)
= Tr(U1* F_h U1 J²)
= Tr F_h − Tr(U1* F_h U1 U1 F U1*)
= Σ_high f − ∫∫ K_h(z)K(z) cos(φ1(y)−φ1(y+z)) dy dz.
The subtracted trace is nonnegative because it is trace of product of two positive trace-class/bounded operators. For the other piece,
||J bar A_h* R||²_HS = Tr(bar A_h J² bar A_h* R²)
= Tr(U2* F_h U2 R²)
= Σ_high f − ∫∫ K_h K cos(φ2(y)−φ2(y+z)).
Here bar A_h=U2* H_h U1* and bar A_h J² bar A_h*=U2* F_h U2. Again subtracted trace nonnegative. Both retain same exact contractions instead of dropping left/right. Each kernel product not pointwise nonnegative, so we do not truncate it or assert such.

The earlier cross inner product is unchanged, giving credited spectral cost Σ_high(4f−2f²) minus twice ∫ s_h²(1+cos α), now additionally minus both norm deficits. The rank best-approximation upper tail and scalar convex tangent summation are unchanged. Aggregate rounded-down positive jumps Δ_i from powers 2..10 as in credited source (allowed separately because each full norm deficit nonnegative, and credited cross integrand nonnegative). λ rounded down because W≥0, c cost up. Let θ(k)=Σ_i Δ_i 1_{|k|>d_i}, G=Σ_i Δ_i K_hi (real even), a convolution with symbol f θ. Then the new extra positive term after sum of all rank tangents is ∫∫ GK Σ_{j=1}² cos α_j. Rewriting cos=1−(1−cos) gives same-slice coefficient λ K²−GK times (1−cos α_j), plus constant 2∫∫ GK. Complete the square:
λ K²−GK = λ (K−G/(2λ))²− G²/(4λ).
Since each 0≤1−cos≤2, the sum of both negative terms is bounded below by −∫∫ G²/λ. Parseval with torus kernels K_L(z)=V^-1 Σ f(k)e^{ikz} yields ∫∫ GK=Σ f²θ and ∫∫ G²=Σ f²θ². Net constant saving in exponent per volume in TDL is
**b_norm = ∫_k f(k)² [2θ(k)−θ(k)²/λ] ≥0**, 
since code checks Σ jumps<λ (λ positive). The modified K kernel is K'=K−G/(2λ), with momentum symbol f(1−θ/(2λ)) in [f/2,f]. This guarantees absolute curvature moment no larger than original f, and K'^2 pointwise nonnegative regardless of real kernel sign. Do not infer positivity of K' itself from Fourier. Form spatial minorants exactly as credited original using signed endpoint and second derivative interpolation; replace only K kernel by K', same 1−cos forms, covariance budgets and second Gaussian integrations. Compactly supported minorants require no claim about K' outside support: positive square term outside is simply discarded, negative term was paid globally by exact Parseval before truncation. Cross term w and spectral rank cost unaffected; both rebates are separate algebraic terms.

## Directed arithmetic changes
For net positive spectral saving, θ constant on each exact cutoff bin, compute lower sum using left k² and right f². bins through13.98 and omitted positive tail safely dropped; 44-bit rounded-down saving. Matched norm rebate 2973097/17592186044416; retune 8340901/17592186044416. To evaluate K' each z endpoint, compute all high-K tails by same shared Simpson nodes/panel Cauchy bound as for full f/g, with sinc exp(z/2), continuous high tail eps; subtract intervals with exact nonnegative jumps/(2λ). The full f curvature bound remains valid because modified symbol≤f. All high-mode f,g Riemann sums converge uniformly on compact z sets, including discontinuous cutoff spheres of measure zero and Gaussian tail; finite-volume square completion and both Parseval terms are exact before taking limit. Prior finite canonical fugacity upper partition bound (positive two slice trace, fixed balanced species), both independent Gaussian tilt inequalities, full normalizations and thermodynamic convergence unchanged. No spin-label entropy transfer or GC equivalence substituted.

Retune MU=.155007252,R=1.357688689,γ_s=.578517335,γ_K=.742587199,δ1=.796342464,δ2=.126483219,eps2=.842027819,w0=.016655864. Exact wider complex strip guard MU≤.156 and (.125+MU)/.45≤.625 ensure Re ω≥x²/.94−.625 for |Im k|≤.5 and T∈(.45,.47). If cos Imω<0 then |x|>πT, code checks (π*.45)²/.94−.625>1.49; 1−e^−1.49>.77. Thus same source 3e^−x²/.94 and2e^−x²/1.88 symbol bounds, verified exp(.625)/.77<3 and exp(.625/2)/.77<2; omitted-tail and Simpson constants unchanged. Analytic g=exp(ω/2)/(1+expω), not nonanalytic complex square root. Full source exact dyadic transform and interval Gaussian quadrature inherited; all guard checks retained. Retune numerical screen used vectorized 8-node Gaussian spatial transform and analytic shell kernels with finite Bessel/trapezoid controls solely for proposals, reproduced prior numerical strict within1.2e−9 and same-parameter norm within~4.6e−8, first90 then400-step Nelder–Mead. Exact retune evaluates more conservative bounds, no approximate screen used as proof. Matched and all numerical logs retained.

## Reproduction
Run normal Python3 with mpmath1.3.0, GPU not needed, one core, no NumPy in strict checker, 2GiB virtual limit. retuned-lower.py exact source and log as frozen; retuned-lower-final.py identical except stricter terminal guard explicitly checks selected outward lower. combined-run-final.py embeds this final lower source and unchanged previous upper_source verbatim; prints final claim.json. Old combined-run.py differs only terminal lower comparison guard, not arithmetic. Independent peer to cold run final combined source, root no PR writes until reviewer. Prior upper proof independent audit7785c000039c7f13207872d8d61d3729a982f57; original combined code c9b1c6b6bc2f1d0f849cea02e8a67046e8f4609a, upper string unchanged. Proposed enclosure width .12184237 (not 1% target). 
- credited-run.py: 9d84c8392d9a993515360de06ea2cbdeda33c5fb
- credited-README.md: 31122a8351469f105e2b8605b7124fc5bddfe130
- credited-claim.json: b23694b0f52247db4b6ec8332b44faf7b4a99585
- credited-cold.log: 66676850b6f44415657c0b09053f8aa148d48edb
- matched-norm.py: f6c2a77bd058dbd5e1775bdf27b588a631298124
- matched-norm.log: 2ac4259d34df5ffb16547d649ea06ea006463699
- retuned-lower.py: 05cfbc7ea5ae20af7374413001967ae3d560b7f0
- retuned-lower.log: 119834d7b5a0407148d933558911e649e2c841b5
- numeric-first.py: 54b17f9f3c88cb6c14843b6433ccfb6e305b9395
- numeric-first.log: 39c47aa99038213ab4fbb52913783cd615eefe76
- numeric-retune.py: 418e4538679d12300b84d5d0ebfd6a621b1c0804
- numeric-retune.log: 505bb55e5e0568494db3850a428d3d2728039439
- combined-run.py: d5fdd7222da3d651389ed072830512dac08b9e27
- claim.json: ca98d67d51a481534b8b84ca4213d696774d2f2c
- retuned-lower-final.py: f080a1168eb9561c10bb67441ff63879ee76a9be
- combined-run-final.py: 3fbfc271aa651c5a292c3d87387e95f1db34d216
