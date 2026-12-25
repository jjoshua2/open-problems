# Continuum H2: symmetry-resolved Temple lower at R15 and proven R^-6 neutral-dispersion order at all R>=100

## Results and exact scope

Actual QMBL open continuum Hchain/chain_2_O_R15_none, two protons fixed R=15 Bohr, one electron per spin population, no orbital restriction. Official source pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16, raw Git blob 77e250eba936ea906cee3f46def79357d632c21e (current/pin previously fetched identical). All energy units Hartree total. New lower -1.000201816426, strict improvement +.005436346325 over best current -1.005638162751 (exact ledger comparator in registry_rows.json). Relative to exact neutral H+H energy -1, binding is bounded above by 201.816426 microHa; ~28x tighter than previous 5638.162751 microHa. Prior independently audited explicit analytical upper packet a3857351b3a4ebff4c9342fd323087f65ea39342c8f07a0f70513a8912c60219 gives binding >=0.526696717 microHa. No claim exact ground state, exact C6, equilibrium atomization or comparison of all ionic fragment channels.

Separate universal physical theorem for every R>=100 Bohr:
  (2997570/500003)/R^6 <= D_neutral(R) <= 3680/R^6.
Lower coefficient 5.995104... from prior explicit dipole-correlated continuum trial for all R>=10, verified symbolic formula in dependency. Upper proven here from localization, ionic repulsion and Temple. Both constants rigorous, but very wide; proves order R^-6, not an accurate van der Waals coefficient or novel literature theorem. No unlisted continuum points added to registry.

## 1. Discrete ground and exact symmetries

Represent one-up/one-down sector by two spatial coordinates in L²(R^6), isometrically antisymmetrized including spin labels. h is one-electron two-center operator -Δ/2 -1/rA -1/rB. H=h(1)+h(2)+1/d+1/R. Friedrichs form domain H¹, Coulomb potentials infinitesimally form bounded. One-body thresholds h0 floor and h1 rank<=2 below h1 proven below. Two orthogonal opposite-parity localized trial combinations both Rayleigh <h1 certify exactly two one-body eigenvectors below h1. P_true their rank-2 projector. Then H >= 2h0+G Q_true+1/R, Q_true=I-P_true⊗P_true, G=h1-h0>0 (drop nonnegative pair interaction); this lower rank-four perturbation of constant establishes essential infimum >=2h0+G+1/R by variational minmax, including continuum. The neutral product Rayleigh lies below -1 (explicit direct cross mean negative in both ranges), strictly below that essential threshold. Hence actual ground exists as isolated discrete eigenvalue. Coulomb Schrödinger semigroup positivity improving on connected R^6 (e.g. Feynman-Kac for finite Coulomb singularities), unique strictly positive ground. H commutes with coordinate swap and simultaneous midpoint inversion, so positive unique ground is even under both. This is a physical consequence, not a restriction imposed arbitrarily on antisymmetry. The first eigenvalue in this subspace is exactly full fixed-population ground. We bound the second minmax level in that subspace, even if continuous.

## 2. One-body gap and approximate low spectral projector

For R15, independently replayed exact prolate Sturm and Legendre tail inertia proofs establish h0=-.567 globally and at most two levels below h1=-.3 (counts one even/one odd). Full prior prolate domain/separation and partner form theory in PARENT_PROLATE_SPECTRAL_PROOF.md; fresh R15 rational Bernstein/Legendre certificates and both replay logs. All m channels accounted by parent comparison (h0 m=0 positivity and m² cost; h1 m=0 radial excited partner lower and m>=1 positive x2+y2). Actual h1 threshold rank not an excited Rayleigh estimate.

Let φA,φB normalized exact 1s orbitals centered on protons. S=<A|B>=e^-R(1+R+R²/3); K=<A|1/rA|B>=e^-R(1+R); J=<A|1/rB|A>=1/R−(1+1/R)e^-2R. Then normalized (A±B) opposite parity Rayleigh E±=-1/2−(J±K)/(1±S), both <h1. Independent prolate integrations of S,K and Newton integral of J provided. By spectral decomposition, overlap defect in each parity <=(E±−h0)/G <= eps=.0013 exact. One true low state each parity; approximate low P1 spanned by A,B. For two-electron product P=P1⊗P1, ||Q_true P||²=||P_true_product−P||² <=D²=2eps−eps², since one-body opposite-parity principal overlaps squared >=1−eps and product overlaps multiply. The equal-rank complementary angle implies ||Q_true Qψ||²>= (1−D²)||Qψ||², Q=I−P. Weighted Cauchy gives
   G||Q_true ψ||² >= G(1−η)(1−D²)||Qψ||² − G(1/η−1)D²||Pψ||²
   >= g||Qψ||²−δ||ψ||²,
g=G(1−η)(1−D²), δ=G(1/η−1)D². Use η=.1 R15, .4 uniform.

## 3. Ionic repulsion lifts the second level in ground symmetry sector

Inside P, simultaneously inversion-even and exchange-even sector has dimension two (products even-even and odd-odd). Define normalized ionic vector I proportional to φA(1)φA(2)+φB(1)φB(2), lies in this P sector. No assumption that true electrons always reside at different nuclei. Moment <I,d² I> = (6+2 S M)/(1+S²), with M=∫|x_mid|² φAφB = e^-R(R⁴/60+R³/4+5R²/4+3R+3). The midpoint transition density symmetric, first moment zero; diagonal atomic expectation difference d²=6. Exact prolate integration of M and bound <I,d² I><7 independently checked.

For a=5/2, bounded positive Coulomb lower W=2a/(a²+d²) <=1/d. Weighted Cauchy for every ψ yields
   <ψ,Wψ> >= |<I,ψ>|²/<I,W^-1 I> >= w |<I,ψ>|²,
w=2a/(a²+7), because I in domain W^-1/2. Thus H >= 2h0+1/R+g Q−δ+w |I><I|. In ground symmetry sector, remove the one-dimensional complement of I within P (ordinary max-min trial subspace); on its orthogonal complement Q and I exhaustion give lower min(g,w). Therefore second minmax level >=2h0+1/R+min(g,w)−δ≥-.835 at R15, no ionic excited-state approximation and no omitted e-e counterterm. W replaces entire positive pair term only once. The constant shifts and projection estimates commute with both simultaneous inversion and swap.

## 4. Neutral trial mean and residual

Use symmetrized neutral state Ψ=(φA(1)φB(2)+φB(1)φA(2))/sqrt(2+2S²). Ground symmetry exact, Ψ∈H operator domain, exponential cusps and Coulomb multiplying terms square integrable. Unsymmetrized normalized ψ0=φA(1)φB(2) satisfies (H+1)ψ0=W_neutral ψ0 exactly, where local u=x1−A, v=x2−B, Rvec=B−A,
  W_neutral=1/R + 1/|Rvec+v−u|−1/|Rvec−u|−1/|Rvec+v|.
No kinetic perturbation terms ignored. Thus ||(H+1)Ψ||² <=2 E_{u,v independent rho}[W_neutral²] by triangle squared and normalization >=2. Variance about actual μ <= this residual around -1. Density rho=e^-2r/π. Direct mean W0 = −e^-2R(4R³+18R²−15R−24)/(24R), by explicit convolution rho*rho(w)=e^-2w(1+2w+4w²/3)/(8π) (prolate integral, independent Newton potentials checked). Exchange off-diagonal correction to shifted mean >=−2SK by discarding positive nuclear/e-e terms. Hence μ>=−1+W0−2SK, since numerator negative divided by1+S²>=1. Upper mean bound by Cauchy sqrt residual norm, at R15 μ<=−.994. No numerical energy estimate used in lower.

## 5. Rigorous mixed derivative cancellation and tail

Let r=|u|,s=|v|,t=r+s. For t<R each interpolated vector remains away from singularity. W_neutral is mixed finite difference of Coulomb function f(x)=|x|^-1, so double integral over α,β∈[0,1] has directional Hessian norm 2/|x|³; distance >=R−αr−βs. Integrate scalar majorant exactly:
  |W_neutral| <= 2rs ∫∫(R−αr−βs)^-3 dαdβ
  = 1/(R−t)−1/(R−r)−1/(R−s)+1/R
  = rs(2R−t)/(R(R−r)(R−s)(R−t))
  <= rs(2R−t)/(R²(R−t)²).
Continuity covers r=0 or s=0. Independent radial distributions are 4r²e^-2r and 4s²e^-2s. On t≤T<R, integrating r^4 s^4 conditional gives beta integral t^9/630. Therefore residual squared near <= (16/630)R^-4 ∫_0^T t^9 e^-2t(2R−t)^2/(R−t)^4 dt. At R15 use T=13; factor after exponential strictly increasing, integrate Gamma monomial exactly on 260 rational intervals with outward exp Taylor. Independent replay uses 520 boxes and different exp(+x) reciprocal Taylor, producing independently stronger enclosure. Prior loose Hessian min-distance bound would give much weaker result.

For t>T, exact probability p=e^-2T Σ_{k=0}^5 (2T)^k/k!, Gamma shape6 rate2. Bound square of four signed Coulomb terms by 4 times sum squares. Split each nonconstant denominator at b=3; outside singular b-ball square <=1/b², so contribution <=p/b². Inside nuclear singular ball, distance from local origin >=L=R−b, density max e^-2L/π, integral of d^-2 over b-ball equals4πb; bound 4b e^-2L. Inside e-e singular ball, difference density convolution decreasing with |u−v|, max at L; contribution <=b/2(1+2L+4L²/3)e^-2L. No conditioning or tail exclusion required (drop t>T indicator only on collision balls). Total far residual bound 4[p/R²+3p/b²+8b e^-2L+b/2(1+2L+4L²/3)e^-2L]. Direct integration produces near <=1.515395921e-5, far <=8.904246034e-7, sym residual squared <=3.208876763e-5. Exact rational saved values and source/endpoint in certificate.json. Temple using μ<second threshold E1 yields
  E_ground >= μ−Var/(E1−μ) >= μ_lo−residual_upper/(E1_safe−μ_hi)
and final exact outward 1e-12 floor -1.000201816426. Independent finer quadrature separately certifies even higher floor, not registered.

## 6. Uniform R>=100 exact proof of asymptotic order

No prolate numerics needed for uniform theorem. Two-slab IMS partition along midpoint z: θ=0 below z=-a, θ=π/2 above z=a, linear in between a=R/8, χA=cosθ, χB=sinθ. Lipschitz gradients and Σχ²=1; IMS kinetic penalty <=π²/(32a²)=2π²/R²<20/R² since π<22/7. On A support, cross nucleus B distance >=3R/8, attraction >=−8/(3R), converse B. Sum shifts <=8/(3R)+20/R²<.029 for R>=100. h>=-.5-.029=-.529. On codimension<=2 subspace orthogonal to χA φA and χB φB, localized functions orthogonal to corresponding exact atomic 1s; atomic hydrogen spectrum next level -1/8, so h rank<=2 below -.125-.029=-.154. Variational E±<=-.5 using J>=1/R−2(24/R⁴)²>K<=48/R³ (e^-R<=4!/R⁴). Thus eps=.078 >=.029/.375. S<=R²e^-R, M<=R⁴e^-R using positive polynomial coefficients, implies <d²>_I<=6+2R⁶e^-2R<7 at R>=100 (e^-R<=24/R⁴). Repeat Section 2–3 with η=.4, G=.375, get E1>=-.952 even dropping +1/R. Essential threshold bound >-1 as in §1.

Uniform residual near T=R/4, factor (2R−t)^2/(R−t)^4 <=(7/4)^2/(3/4)^4 R^-2. Extend positive gamma integral to infinity Γ(10)/2^10=9!/2^10. Result <=(784/9)R^-6. Tail p<=3(R/2)^5 e^-R/2; b=R/4, L=3R/4, close polynomial 1+2L+4L²/3 <=R² at R>=100. Far ≤ (588/32)R³ e^-R/2 + R³ e^-3R/2. Multiply by R^6, use e^-x<=n!/x^n with n=50 for first and24 for second, bounding denominator worst R=100, coefficient <1. Sym residual ≤2(784/9+1)/R^6. Thus μ_hi=-.9999 valid uniformly by Cauchy; μ_lo>=-1−5R³e^-2R>=-1−R^-6 by same exact exponential factorial bound. Temple gives D<= [1+2(784/9+1)/.0479]R^-6 <3680R^-6. All uniform scalar constants checked exactly in universal.py. Existing independent symbolic dipole trial guarantees D>= (2997570/500003)R^-6. Together genuine two-sided asymptotic-order theorem over continuous interval R≥100, not exact C6 value.

## Reproduction and dependencies
Python/SymPy. python certify.py recomputes source, spectral and point lower; python independent.py independently integrates hydrogenic formulas and refined rational quadrature, source/endpoint check. python universal.py checks exact uniform constants. Optional generating spectral witnesses gap_refine.py/long_ground_rank.py/long_rank2.py uses SciPy. Full prior prolate proof for domain and rank transfer provided. Prior universal upper symbolic proof archive pinned by hash above; replay it separately for lower binding guarantee, not needed for new lower energy or upper binding bound. Source license included. No registry changes or submission by this proof author.
