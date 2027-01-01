# Collective relative-force estimate and adaptive dangerous-pair noise: exact weighted descent criterion
Source-only mathematical follow-up, no target/catalogue computation or finite energy claim. Uses uniform compensated-Poisson moment proof SHA9c1ff915af4b808306c33f3fa88eea41a05d5bf1b6f7a9678f61d699e997cd4a (independent review pending), actual signed local-premium architecture SHA7397f243ad2408902e686c08cc177f3827bc93836236d9f667629085d37b70b9, smooth majorizer SHA1dd408136cc08d2139ef282e01134be3de1c498a0a7ae07fdd91a41006aaea8a reviewed SHA4a3dde98d0fc5f38e456947fb90c84e81f702eb38a44c746f0de5fbb3efcde9d, chart-free actual triangle coverage SHA3770004e129b6105e13b99fc63640923bbfae6393c1edd7df3619aede9514681, and standard saturation obstruction SHA0dea50291c950f2ca5a99f30cfe3b86453c31bada901307fe78718f34770bc7b. Exact original FORCE.md Git e0ee9e7c9bf112f69eea49ca979ce12823d3b04c. New result: actual state/force-weighted criterion for competitive leading descent, independent generic exact Taylor polynomial, regular-neighbor relative contraction certificate, and a specific obstruction to naive quadratic-scale pair estimates. The required small force-weighted dangerous incidence remains open.

## 1. Exact universal relative-force bound (collective cancellation)

For F(x)=x/|x|³ and any x,y nonzero, 
  |F(x)−F(y)|≤|x−y|(|x|^-3+|y|^-3).                         (A)
Proof by scaling smaller radius to1, larger t≥1, cosine c. Squared RHS minus LHS is affine decreasing in c, since c coefficient =−2(t+t^-2+t^-5)<0. Thus suffice c=1. For t>1 divide unsquared inequality by t−1, obtaining (t+1)/t²≤1+t^-3, equivalent (t−1)²(t+1)≥0. t=1 is immediate.

For periodic tagged physical force g=∇V, compare two distinct labels i,j at any chosen lift separation r. Both tagged sums may include all their nonzero own images, whose net force is exactly zero. In the difference, match all source lifts except the two source coordinates i,j themselves. Those two missing terms combine to mutual magnitude 2/r², and their two directed inverse cubes are included in A_lift,i+A_lift,j. Every remaining matched source satisfies (A); the resulting difference series is absolutely convergent (r fixed, inverse cubes summed), and equals the physical gradient difference by the original Ewald convention because conditional far gradients are taken in a common neutralized periodization. Equivalently differentiate the exact periodic Gaussian pair kernel and subtract the two tagged expressions before summing lifts. Thus
  |g_i−g_j|≤r(A_i+A_j),  A_i=A_lift,i.                      (B)
For q_i≥A_i and b_i=g_i/q_i,
  |b_i−b_j|≤2r+|b_min|(1−q_min/q_max),                      (C)
where min means the smaller q endpoint and max the larger (tie arbitrary). Derive by writing difference as (g_i−g_j)/q_max plus corresponding residual at min. In particular if q_i=q_j=H floor, |b_i−b_j|≤2r even if the individual g and b are large because of a mutually nearly common far force. This is relative collective control rather than amplitude cap. All same-label own images have b difference zero.

## 2. Sharper longitudinal contraction on actual all-good adjacent floor pairs

Assume shortest period d>3a, both endpoints outside F of verified actual face coverage, and actual nearest edge r in [a(1−ε),a(1+ε)], ε≤1/100. They are good, each has exact six-star with radii/angular error≤ε, and common edge belongs to two all-good faces. Fix orientation i=(0,0), j=(r,0), e=(i−j)/r. Write p0=a^-3. For the union of the two six-stars, align each star by the actual common edge; each of its six direction slots differs from its ideal ray by at most 5ε, so its neighbor vector differs from ideal length-a vector by ≤6ε a. In the common frame, the displacement of j relative to ideal a is ≤εa, so both centers' source vectors deviate from ideal by ≤7εa. Shared face neighbors correspond to the two ideal shared slots (orientation by face), and no other unmatched slots can coincide because distinct ideal points are ≥a apart and errors ≤7εa each. Thus the eight other source lift coordinates are exactly the shared two and six unique slots. Under d>3a the union contains no nonzero own image of either root (every union source is within 2a(1+ε)<3a of each root), but other physical labels can occur at distinct translations. Such distinct lifted source coordinates are separate summands in each full periodic force and inverse-cube incidence; repeated physical labels are permitted and never identified. Common shared source lift coordinates are counted once in the common union, with their correct separate endpoint incidences.

Define the local improvement W = endpoint inverse-cube incidence in this common union (including mutual pair) minus its longitudinal gradient difference divided by r. For all remaining matched sources use (A) and retain only their longitudinal upper bound. Then e·(g_i−g_j)/r≤A_i+A_j−W. In units a=1, ideal i=(0,0),j=(1,0), other source k=(x,y) contributes W_k=(1+x)|k|^-3+(2−x)|k−j|^-3. Explicit union:
* Mutual pair contribution 4.
* Two shared sources x=1/2, distances1: 3 each.
* Two outer axial sources x=−1 or2: 3/8 each.
* Four outer slanted sources x=−1/2 or3/2, distances1 and √3: 1/2+5/(6√3) each.
Hence W_ideal=p0 M, M=51/4+10/(3√3).

Robust perturbation: all ideal source distances ≥a and actual relative-vector error≤7εa, so along straight comparison path length≥.93a. Each inverse-cube term error≤21ε/(.93)^4 p0<29ε p0. Each F vector error≤14ε/(.93)^3 a^-2<18ε a^-2; dividing by r≥.99a adds denominator discrepancy ≤ε/.99 per ideal norm, so each contraction component error <20ε p0. There are 16 endpoint terms and mutual improvement exactly4/r³ error≤12ε/(.99)^4 p0<13ε p0. Therefore W≥p0(M−800ε). This coarse bound is explicit, no target parameter search.

For floor-floor q_i=q_j=H, combining with A_i,A_j≤H gives
  e·(b_i−b_j)/r ≤ 2−p0(M−800ε)/H.
Fix τ=1/4 and actual drift d_e=−τ(b_i−b_j). Then |d_e|≤r/2 from (B), and longitudinal fraction u=e·d_e/r≥−7/40 whenever
  H≤(10/13) p0(M−800ε).                                   (D)
This is a concrete regular-neighbor safe criterion, with actual orientation and source membership. It does not assert all pairs are safe: off-shell pairs, non-floor q, or bad neighborhoods require separate weighted control. For good off-shell pairs with r≥λa, the six local forces at each endpoint nearly cancel (same 6ε direction/radial bound); unmatched local sources cross to the other endpoint with outward rather than inward longitudinal sign because their distance from their own center is ≤a(1+ε)<r. This provides a weaker local improvement close to 12p0, but does not suffice alone for the sharp threshold (D).

## 3. Exact signed Taylor certificate on safe displacement pairs

Normalize r=1. Let u=e·d, w=|d|²−u². Define safe pair by |d|≤1/2 and u≥−7/40. Then 
  [(1+u)²+w]^-1/2 ≤ 1−u+u²−w/2+(7/33)(u²+w).            (E)
This is a signed Hessian Taylor upper with certified residual coefficient 7/33, not the prior uniform path relative norm estimate. For fixed u, difference of LHS and RHS convex in w∈[0,1/4−u²]; check endpoints. At w=0 exact remainder −u³/(1+u)≤(7/33)u². At w=1/4−u², RHS=245/264−u+3u²/2 positive (discriminant negative). Squaring gives required polynomial
  P(u)=21341−166600u+283800u²+1064448u³−888624u⁴+1254528u⁵≥0.
Exact Bernstein certificate: for interval [a/40,b/40], coefficients of degree5 Bernstein form multiplied by 10·40^5 are the following integer rows (all positive):
 [-7,0]: 53701898365440,48569577652480,41851837337600,34685068800000,27824128000000,21853184000000
 [0,4]: 21853184000000,18441216000000,15319859200000,12598113075200,10366778081280,8711302021120
 [4,8]: 8711302021120,7055825960960,5976208834560,5557898444800,5880989941760,7033072189440
 [8,12]: 7033072189440,8185154437120,10166227435520,13063880048640,16973194854400,22009594511360
 [12,20]: 22009594511360,32082393825280,46663532544000,66676391936000,93369794560000,128729088000000.
Exact reproducibility: if P(u)=Σ p_j u^j, define integers c_k=Σ_{j≥k} p_j binom(j,k) a^(j−k)(b−a)^k 40^(5−j). The row entry k equals Σ_{m≤k} c_m binom(k,m)·10/binom(5,m). All denominators divide10. This proves (E) on full fixed safe domain, no physical data.

## 4. Strong noise-only bound for positive compensated Poisson

Retain L_s=3s³/[2π(r²+s²)^(5/2)] and exact pair K_{a,b}(r) from previous note (a,b are noise scales here, not lattice spacing). Then for any r>0,
  K_{a,b}(r)−1/r ≤ (a²+b²)/(2r³).                          (F)
Proof scale r=1, z=(a+b)², p=ab∈[0,z/4]. Difference to RHS affine in p, so check p=0 and p=z/4. At zero, K0=(1+2z)/(1+z)^(3/2), derivative (1/2−z)/(1+z)^(5/2)≤1/2; K0(0)=1. Balanced Kb=(1+(11/4)z+(5/2)z²)/(1+z)^(5/2), derivative (1/4+(7/8)z−(5/4)z²)/(1+z)^(7/2)≤1/4 by Bernoulli (1+z)^(7/2)≥1+(7/2)z. Hence Kb≤1+z/4. These are exactly RHS 1+z/2−p in the two endpoint cases. No asymptotic approximation.

## 5. Adaptive dangerous-pair noise, exact force-weighted incidence criterion

At fixed X, freeze b=g/q and x_i=τ b_i. For every unordered other-label lifted pair e, r_e, d_e the drift difference, declare dangerous if |d_e|>r_e/2 or ehat·d_e/r_e<−7/40. All dangerous images occur in finite physical radius at fixed X because label drifts finite. Let s_i = one half the largest |d_e| among dangerous edges incident on i, zero if none. This is a measurable translation-equivariant periodic label scale, not differentiated. Every dangerous edge satisfies S=s_i+s_j≥|d_e|. Independent compensated noises of those scales yield the exact torus Coulomb pair convolution with zero mode unchanged, as proved in previous uniform moment note. Same-label images use common noise and are unchanged; no change of background. The finite shifted centers on dangerous pairs where a collision might occur are mollified. Far differences after subtracting the physical drift gradient absolutely converge by O(r^-3), and K−f_0 image correction has zero integral and absolutely convergent periodization. Thus energy expectation is exactly the neutralized sum, no pure-Poisson +2πS term or uncentered noise.

For safe pairs, shifted distance≥r_e/2. Apply deterministic (E), then (F) to shifted potential; the extra noise cost≤4(s_i²+s_j²)/r_e³. For dangerous pairs, exact softened inequality (2) from previous note and bound K≤f_S+3√2 S²/r³ imply
  K≤1/r−ehat·d/r²+(4/7)|d|²/r³+6√2(s_i²+s_j²)/r³.
To retain the initial signed term (1/2)dᵀH_e d, which is ≥−(1/2)|d|²/r³, pay extra ≤(15/14)|d|²/r³. Since |d|²≤S²≤2(s_i²+s_j²), the resulting cost coefficient ≤15/7+6√2<75/7. Thus all pairs retain signed initial Hessian, with safe extra (7/33)|d|²/r³ plus a common bound (75/7)(s_i²+s_j²)/r³. Sum unordered pairs; q majorizes actual full signed quadratic by 2Σ q|b|², and q≥A. It follows
  E[V(X−x+ξ)]−V(X)
  ≤−τ Σ g·b + τ²(1+14/33) Σ q|b|² +(75/7)Σ A_i s_i².
No deterministic step path required for dangerous pairs; safe pairs have finite Taylor line, and all exact remainder terms are bounded. With b=g/q, energy lower and expectation give the conditional descent
  D≥[τ−τ²(1+14/33+(75/7)Θ)] mean |g|²/q,
  Θ=Σ A_i s_i²/(τ² Σ q|b|²)                               (G)
(with Θ=0 when denominator zero). This is the actual force-weighted local incidence ratio of dangerous amplitudes, not population defects or global maximum displacement. If one establishes Θ≤θ_* for all configurations, or the corresponding weighted inequality after state averaging, then (G) proves direct moment with constant inverse κ(θ_*). At τ=1/4, Θ=0 gives κ=85/528, which is competitive in the optimistic ideal leading ceiling. But target coefficient c*=.35997 needs κ≥2π^(3/2)c*²/(u² H)≥2π^(3/2)c*²/9>4/25, using u²H≤9 and elementary π>3.14,sqrtπ>1.77. Thus even ignoring every derivative and trace loss, (G) requires Θ< (7/75)(36/25−47/33)=91/61875. This is a very small weighted dangerous incidence requirement. No result presently establishes it. In particular existing T2, A6, meanΦ bounds control unweighted geometric defect charges, not their force-squared correlation. This is a tangible quantitative target for the next mathematical step, not a claimed finite lower.

## 6. Why naive quadratic-scale uniform pair bound is invalid; scope

For proposed s_i=k|x_i|²/r_min,i, every dangerous pair has |d|>7r/40; since r_min,i,r_min,j≤r, the sum scales≥k(|x_i|²+|x_j|²)/r≥(k/2)|d|²/r≥(7k/80)|d|. Thus k≥80/7 suffices to cover dangerous pairs, but may grossly oversmooth their neighbors. Restricting scale to dangerous incidence or choosing the exact max construction above is strictly more economical for the proof.

No generic pairwise quadratic remainder estimate using only |x_i|²+|x_j|² can hold for this quadratic-scale family with arbitrary r_min/r. Explicit unrelated generic limit r=1, x_i=x_j=δ times a fixed unit vector, d=0, r_min,i=2kδ², r_min,j fixed>0. Then s_i=1/2,s_j→0 as δ→0. Exact pair expected kernel tends K0(1)= (3/2)/(5/4)^(3/2)>1, whereas any such quadratic RHS tends1, even with full initial signed Hessian (d=0). This is an obstruction to the generic pair estimate only; at actual configurations very small r_min makes A_i huge and may dominate that oversmoothing cost. Also the actual g/q displacement may not attain these arbitrary amplitudes. Consequently a meaningful global solution must exploit actual weighted incidence and force correlation, such as Θ in (G), rather than assert a universally sharp pair constant.

The relative-force lemma and safe-neighbor certificate show precisely why common far force need not cause independent-amplitude saturation. However non-floor edges, nonregular neighborhoods, and even some floor off-shell pairs remain uncontrolled in the required force-weighted sense. No claim that (G) is numerically adequate, no actual parameter/cell evaluation, no scientific finite result or phase inference. Independent mathematical review required.