# Explicit moderate-scale squared-shortfall constant from the primary deleted-quotient certificate

Analytic source-only result, 2027-01-01. No catalogue instance, target arithmetic, parameter scan or physical lower bound. This replaces the existential shortfall constant in the previous independently reviewed variable-disk lemma (SHA256 520acd60f3a56bde28aeb4b542a78e4e7a18954ab3d0470987fc18b236dceb8d). The fixed scale is t in [4,5]. In fact the same argument controls **all directed short-edge squared shortfalls**, not merely the nearest-neighbor shortfall per label.

## Source pins and hypothesis

Pinned primary OpenAI math commit a2bbc6fd79ca59f967fa6599169d1e688ca75185, files under lean/OAI/Analysis/Triangular/:
- Basic.lean Git blob 0aa100fe19f4f25972904eed987233aa10f5199e: h=17/50, b=sqrt(3)/2, Z=391/1000, z=gaussianZ(alpha)=1/[pi(alpha/b-h)], normalizingDen(z)=Q(1) z exp(1/z).
- GaussianMinorants.lean blob 4fc8755e2a961872e6656a0f55f19be7cf8ff706: sharp_gaussian_minorants_with_construction.
- Construction/Normalization.lean blob 58632350cf08bd91eba7e1da906180f33f383872: actualSchwartz_apply, gaussian_normalization, actualSchwartz_signs, actualSchwartz_node, actualSchwartz_fourier.
- Signs/OrdinaryComparison.lean blob 06ddf057532aaec5c587326d45cacf6b849b500b: near_negative_polynomial, ordinaryOffset_actual, near_ordinary_deleted. The first cell (n=0,y=0) is ordinary, not the exceptional right-hand first cell.
- Signs/DeletedAccuracy.lean blob a0cf34ad7d0d27042553b04e2410b3dea3fd1d6d: deleted_accuracy, nearError(0,0)=18/1000, including the full actual correction/tail and finite Taylor error.
- Signs/GaussianDeleted.lean blob 8f4b5933ed8f76682f23e88b1dc3e7f9cdd0ac80: gaussian_deleted_left, gaussianG_second, Q_one_pos.
- Signs/NearSigns.lean blob 6b991f3cb3e784d6d08e76ea9e7b9e48459cafd3: near_cell_cover explicitly maps s in [0,1] to n=0,y=0,tau=1-s; exact value/derivative tangency is used in nearCell_signs.
- Primary Main.lean and Schwartz/GaussianPair.lean also checked: largeGaussianPair for alpha>=1 uses the exact actualSchwartz pair, not an arbitrary merely sharp minorant. Thus the strengthened deleted-quotient properties may be used for the same positive Fourier minorant; the ordinary sharp theorem alone would not imply them.

Research source RIGIDITY.md Git blob 3d213c83ec7d72744a53bd8e9632aab6e00c03b5 at ba4097d528fdbd5b33915b72d8e44c676bd4b4eb. Unit density periodic points, a=1/sqrt(b), s=b|x|^2, including all nonzero period lifts and excluding only the origin. Its nonnegative minorant discrepancy decomposition (1) and Coulomb normalization (2) are used unchanged: l(t)=L(t)/N>=0, integral l(t)t^(-1/2)dt=2a sqrt(pi)D, D=w(X)-w(A), with regular self term included.

## Direct proof

Set alpha=bt/pi, fixed t in [4,5]. Since 4b=2sqrt(3)>22/7>pi, alpha>1 and the large-parameter actual construction applies. Put u=1/z=t-pi h. Then z>0 and z<=Z by the primary gaussianZ_bounds (also follows from the elementary strict inequalities below). Let J(s)=actualJ(0,z,hz,hzB,s), G(s)=gaussianG(z,s). IMPORTANT notation: this is full actualJ with side index zero, not the separately named actualJ0 which subtracts the P barrier in FarSigns. Q=Q(1)>0.

For each s in [0,1] use n=0,y=0,tau=1-s. The source's nearNode=1 and nearDisplacement=-1 on this cell. It proves for the actual parameter vector e=actualParameter(z) lying in ParameterPolytope:
  nearError(0,0) < sum_r ordinaryOffset(0,r)e_r - finiteTaylor(0,1,-1,e,tau).
The sum is exactly Q/(2Z) by ordinaryOffset_actual. Independently, deleted_accuracy gives
  |deletedSecond(J,1,s)-finiteTaylor(0,1,-1,e,tau)| < nearError(0,0).
Combine, retaining the numerical gap rather than replacing it by the ordinary nonnegative comparison:
  deletedSecond(J,1,s) < Q/(2Z).
This is universal on the closed cell, including s=0 and the deleted value s=1; no unresolved interval between sample points and no estimate of matrix inverse or coefficient cancellation. Gaussian_deleted_left at m=1, v=s-1<=0 gives
  deletedSecond(G,1,s) >= Q/(2z).
It follows that
  deletedSecond(G,1,s)-deletedSecond(J,1,s) > (Q/2)(u-1/Z).
The exact first-shell interpolation gives G(1)=J(1), G'(1)=J'(1). From the definition of deletedSecond, multiplication by (1-s)^2 yields
  G(s)-J(s) >= (Q/2)(u-1/Z)(1-s)^2,
strict for s<1 and equality at 1. The cutoff regime has u>1/Z, so the coefficient is positive.

The normalized sharp Gaussian minorant is f_t(a sqrt(s),0)=exp(-pi h s) J(s)/[Q z exp(u)], and the Gaussian exp(-ts)=exp(-pi h s)G(s)/[Q z exp(u)]. Thus
  exp(-ts)-f_t(a sqrt(s),0)
    >= [u(u-1/Z)/2] exp(-u-pi h s)(1-s)^2
    >= [u(u-1/Z)/2] exp(-t)(1-s)^2,
since 0<=s<=1 and u+pi h=t. This normalization is exactly the radial coordinate s=b|x|^2 in RIGIDITY and the same f_t as in its positive Fourier / direct-space decomposition. For all s>1 the original global minorant still ensures nonnegative slack, so discarding them costs nothing.

For a transparent rational constant, pi<22/7 gives
  u >=4-pi(17/50)> 513/175 >29/10,
  u-1000/391 > 513/175-1000/391 >1/3.
Also e<11/4 by the factorial series, since the sum through n=3 is 8/3 and the remainder is at most (1/24)/(1-1/5)=5/96; consequently e^5<(11/4)^5=161051/1024<160, and exp(-t)>=exp(-5)>1/160. Hence the full uniform slack bound on 0<=s<=1, t in [4,5], is
  exp(-ts)-f_t(a sqrt(s),0) >= c (1-s)^2, c=29/9600,
with strict inequality for s<1. These conservative inequalities are derived from the entire fixed t interval; no target choice or scan.

By nonnegative direct slack and positive semidefinite Fourier remainder,
  l(t) >= c * N^(-1) sum_i sum_{x in X minus origin, s(i,x)<1} (1-s(i,x))^2.
Let S denote the repeated directed sum per particle. It is finite for any fixed distinct periodic configuration. Integrate on the fixed interval, using the nonnegative contribution of all other t:
  2a sqrt(pi) D >= c S integral_4^5 t^(-1/2) dt >= c S / sqrt(5).
Since pi<4b, 2a sqrt(pi)<4, and sqrt(5)<9/4. Therefore
  S <= (86400/29) D < 2980 D for D>0,
and S=0 for D=0. Uniformly one can state S<=2980 D. This estimate explicitly counts every short directed edge, including any nonzero image of its origin label. It needs neither minimum separation, cell shape, graph regularity, nor choice of a measurable family of minorants: l(t) is the actual Gaussian function and the lower inequality holds pointwise for the same normalized sharp construction.

Immediate consequences: with u_i=(1-min_{x neq origin}s(i,x))_+, mean_i u_i^2 <= S <= 2980D. For every 0<sigma<1, the fraction of labels with a neighbor closer than sigma*a is <=2980D/(1-sigma^2)^2, polynomial instead of the previous threshold-dependent high-scale exponential. The previous variable-disjoint-disk weight loss omega_i obeys mean omega_i <=2980 D/[4 sigma^2(1-sigma^2)] (same prior elementary square inequality). Because the bound holds for the full directed short-edge sum, weighted incidence estimates may also exploit it directly rather than repeatedly count every close label.

## Meaning and limits

This is a substantial explicit quantitative radial-defect lemma, supplied directly by the source's retained left-cell deleted-quotient margin. The older existential C_short=C5+Kdeep and huge Kc were not unavoidable. It requires the full certified primary comparison and its uniform error terms, not only the existence of sharp Gaussian minorants. The coefficient ~3e3 is still large for a near-shell finite-quantum improvement, and dividing by small threshold slack squares or paying geometric boundary/degree penalties can worsen it substantially. No finite coefficient rescue, physical phase, lower-bound row, or catalogue result follows on its own. No target or numerical execution was performed. Next meaningful use is to replace hard tag incidence by the new full directed radial-defect weight, and independently establish occupancy/angle compatibility costs without converting back to massive Kdeg. 
