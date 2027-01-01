# Smooth local six-star defect majorizer and bounded diagonal metric derivatives

Source-only analytic construction, 2027-01-01. No target, catalogue, numerical search, quantum integration-by-parts conclusion or finite energy claim. Builds on independently verified/published chart-free actual face coverage SHA3770004e129b6105e13b99fc63640923bbfae6393c1edd7df3619aede9514681; raw local defect-premium descent architecture SHA7397f243ad2408902e686c08cc177f3827bc93836236d9f667629085d37b70b9 (separate independent review pending at time of drafting); previously reviewed full short/two-sided radial and six-star angular estimates SHA7643a8756a77c564de2007f8268bf28c1584a474aa46b9a75642023915ef1d64, 7654b80c4f0d973ecfa3e4c321165ac9106454a44d84f4d941722b63597bd560, 56cb77495a8632c4e4d5f45495ab824a1799737d9beb25c5472575188a04264b; weighted incidence SHA6cbdcb1f2c4113b6c6eaca090abf5f06b3adbf4ab5043396d0e14a617b5aeafa. FORCE.md Git blob e0ee9e7c9bf112f69eea49ca979ce12823d3b04c at b76b0f469516082ec24182ee15277fecd8eae90e. Hubbard's smooth radial-only taper lane is independent and does not yet majorize hard geometric face defects.

Distinct result: explicit smooth functions upper-majorizing the hard bad-site and one-hop defect memberships; mean loss is linear D; diagonal derivative controlled by local inverse-cube trace to power1/3 without hard degree cap. This produces a locally Lipschitz majorizer of the raw metric, with diagonal derivative bound proportional to q^(4/3), sufficient for a later careful weak-derivative/divergence proof, not asserted to yield an adequate finite coefficient.

## 1. Fixed geometry, cutoffs and functions

Density-one periodic lift X, scaled nearest spacing a, s_ij=|x_i-x_j|²/a², all distinct positions. Use original FORCE shortest period d>3a for the derivative argument (not required for pointwise membership/mean). This guarantees at most one lift of a given label in each compact support of radius λ2 a, no own image within that support, because 2λ2<3. The full periodic tails still include all lifts. Fix 0<ε<=1/100, λ=6/5 as before, and λ2=61/50. Then λ<λ2<sqrt(3/2) and λ2<3/2. No target-selected cutoff. Good/bad, F, E_sh (near-shell), E (good-good graph) are exactly as in chart-free coverage: good degree n_i=6 within λa, each radius differs from a by at most εa, each cyclic gap differs from π/3 by at most ε; F includes all roots at distance<=λa of a bad lift, including bad themselves.

Define p(u)=1 for u<=0, p(u)=1−10u³+15u⁴−6u⁵=(1−u)³(1+3u+6u²) for 0<=u<=1, p(u)=0 for u>=1. This is C² matching at both ends, nonincreasing. For the middle interval, p'=-30u²(1-u)², hence |p'|<=30 p^(2/3). Define saturation R(x)=1−p(x) with derivative |R'|<=30, R=1 iff x>=1 for x>=0; 0<=R(x)<=min(1,10x) for x>=0 by the explicit polynomial. Define radial weights for actual pair length r:
  θ(r)=p(2(|r/a−1|−ε/2)/ε),
  χ(r)=p((r/a−λ)/(λ2−λ)).
Thus θ=1 in |r/a−1|<=ε/2, θ=0 for |r/a−1|>=ε; χ=1 through λa, zero from λ2 a outward. They are C² as functions of displacement even at zero (flat there); θ constant near the absolute-value corner. Their radial derivative bounds are |θ'|<=60/(aε), |χ'|<=1500/a χ^(2/3) since λ2−λ=1/50. All sums below are over actual off-origin lifts with these compactly supported weights.

Let c_jk=(unit displacement i→j)·(unit displacement i→k) in [-1,1] when both directions defined; its occurrence is multiplied by θ_jθ_k supported away from the origin. Define polynomial
 h(c)=(c−1/2)²(c+1/2)²(c+1)².
Its roots are exactly the ideal pair cosine values and it is nonnegative; |h|<=64, |h'|<=192 on [-1,1] by bounding each of six factors by2, summing six derivative products. Put
 E_i=(sum_j θ_ij−6)² + sum_j χ_ij(1−θ_ij)
       + sum_{j<k off origin} θ_ij θ_ik h(c_jk),
 η=ε²/1000,
 φ_i=R(E_i/η),
 U_i=φ_i+sum_j χ_ij φ_j,
 Φ_i=R(U_i).
The angular sum takes unordered pairs of distinct lifts; terms with θ=0 extended as zero. Smooth away from collisions, indeed radial factors make local E functions safe at coincident positions as well. All definitions periodic and translation-equivariant; countable locally finite support sums of smooth functions remain smooth, with repeated labels treated by lift positions and φ_j periodic in the label. No hard angle ordering used by any of these defining smooth functions.

## 2. Explicit smooth majorizer: φ_i=1 on every bad site, Φ_i=1 on F

It suffices to show E_i<η implies the point is good. Since η<=1/4, |sum θ−6|<sqrt(η)<1/2. Only neighbors within λa have nonzero θ. Thus n_i>=sumθ>5.5, so n_i>=6. Moreover n_i−sumθ=sum_{r<=λa}(1−θ)<=E_i<η, using χ=1 there. Hence n_i<6.5+η<7 and n_i=6. This simultaneously excludes all underdegree and arbitrarily high overdegree cases. Each of the six has 1−θ_j<η, hence θ_j>1−η>=3/4, and by support each actual length lies strictly within the good tolerance (otherwise θ=0 and radial penalty≥1). No radial transition or boundary case evades the implication.

Suppose a six-star angular gap violates |gap−π/3|<=ε. Since the gaps sum2π, either there is a short deficit >ε directly or a positive excess >ε whose compensation requires one of the at most five deficits to exceed ε/5. In either case some short gap θ_gap has d_gap=π/3−θ_gap>ε/5. For θ_gap in [0,π/3], cosine concavity gives cos(θ_gap)−1/2 >= [3/(2π)] d_gap >3ε/40 (using π<4). The cosine is >=1/2, so h(c)>= (c−1/2)² because other two squared factors >=1. Both θ weights on this pair exceed3/4, hence their product>1/2. Its one term in the nonnegative angular sum is therefore >9ε²/3200>η, contradiction. This covers zero gaps, angular wrap and arbitrary other directions. Hence E_i<η indeed implies good. Since φ_i<1 iff E_i<η, every bad i has φ_i=1. If a root is itself bad or has a bad lift at distance<=λa then its U_i>=1 (χ=1), so Φ_i=1 throughout F. This conclusion depends on the exact six-star definition, not a probabilistic or approximate soft count.

## 3. Mean smooth defect bounded by the actual full directed charges

From prior lemmas let S=mean full directed (1-s)_+², T2=mean full directed (s−1)² for s<=3/2, Bdeg=mean|n−6|, A6=mean unweighted selected-six angular squared deviation (zero when n<6). All explicitly linear D. Let p_bad<=Bdeg+(T2+A6)/ε². We need not bound E at a clustered bad point because φ<=1 there.

For a good i, exactly six neighbors lie within λa, and all are within good radial shell. Let R_i denote sum of (s_ij−1)² over those six, and A_i,ang their full cyclic gap squared error. Put L_i=sum_inside (1−θ_j), 0<=L_i<=6. Since 1−θ_j is zero in the tighter band and <=1 elsewhere,
 L_i<=4 R_i/ε²
because |r/a−1|>ε/2 implies |s−1|>=ε/2. Then count square equals L_i²<=6L_i; inside χ radial-loss sum equals L_i. Outside λa, θ=0 and χ can be nonzero only through λ2 a, where s>=λ² and s<=λ2²<3/2. The outside χ sum is bounded by T2,i,out/(λ²−1)². For the angular term on a good star, any pair corresponds to a cyclic arc of k∈{1,...,5} actual gaps. The total actual angular difference compared with kπ/3 has square <=k sum_gap_errors²<=5 A_i,ang. Its angle cosine differs from ideal root cos(kπ/3)∈{1/2,−1/2,−1} by at most the angular difference (cosine 1-Lipschitz). The other two squared factors in h contribute at most16, hence h(c)<=80 A_i,ang per pair, and there are 15 pairs. No additional terms since θ support near shell. Thus
 E_i <= 28 R_i/ε² +T2,i,out/(λ²−1)² +1200 A_i,ang     on good i.
Consequently
 bar φ <= p_bad +(10/η)[(28/ε²+1/(λ²−1)²) T2+1200 A6].     (M1)
(Using T2 for both positive terms is conservative.) This establishes a mean linear D even with arbitrarily many short neighbors around bad sites; no unbounded polynomial moment enters because φ saturates there.

The earlier 49/392 lattice-square incidence proof also applies to radius λ2 a: λ2<3/2 still forces neighboring squares of side a/2 to differ by <=3 in each grid index. Reverse periodic incidence of χ, and use 0<=φ,χ<=1:
 mean U <=bar φ+mean_j φ_j * number of neighbors within λ2 a
         <=50 bar φ+392 S.
Since R(x)<=10x for x>=0,
 bar Φ <=10(50 bar φ+392 S).                                 (M2)
Both (M1),(M2) explicit linear D; no state-dependent estimate of a large unweighted polynomial E, and no Gaussian subset at a new scale. These crude constants can be large but suffice for logical smooth domination and mean control.

## 4. Explicit diagonal derivative bound

Let A_i=A_lift,i=sum_{all off-origin lifts} r^-3; denote own-coordinate partial derivative by ∇_i. The derivative step assumes d>3a as above, so no support contains two lifts of one label. For a good point A_i>=6/[(1+ε)^3 a³] >1/a³. Use this to absorb ordinary constants 1/a into A_i^(1/3). All estimates below are exact norm upper bounds, not tight.

First on E_i<η (the only possible support of a nonzero derivative of φ_i), point i is good, and sum_outsideλ χ<=E_i<η. The number n_out of neighbors in the χ transition support (λa,λ2 a) is at most (λ2 a)^3 A_i. By Hölder and |χ'|<=1500/a χ^(2/3),
 sum_outsideλ |χ'| <=(1500/a) n_out^(1/3) (sum_outsideλ χ)^(2/3)
                   <=1500 λ2 η^(2/3) A_i^(1/3).             (D0)
This is the essential saturated derivative treatment of unbounded local count: an ordinary linear or nonflat cutoff would not yield the same count exponent.

Only six neighbors can have θ nonzero. For ∇_i E_i, the count-square derivative contributes <=360/(aε) (|sumθ−6|<1/2); inside χ radial-loss term another <=360/(aε). Outside radial-loss derivatives are bounded by (D0). In an angular pair term, derivative of θ_jθ_k times h costs <=2*60*64/(aε)=7680/(aε), and derivative of h(c) costs <=192*(1/r_j+1/r_k)<=576/a, since θ_jθ_k active only when radii >=a(1−ε). On boundary θ=0 its derivative vanishes by the flat cutoff, so the same bound is valid wherever the angular derivative is nonzero. There are at most15 active pairs. The total of the fixed six-star terms is bounded by 125000/(aε): indeed 720+15*7680+15*576<=125000 and ε<1. Therefore
 |∇_i φ_i| <= (30/η)[125000/ε+1500λ2 η^(2/3)] A_i^(1/3)
on E_i<η; on E_i>=η the derivative vanishes including the flat transition endpoint.

For j≠i, ∇_i φ_j is zero unless an actual lift of i lies within λ2 a of j and E_j<η (or at flat endpoints where derivative zero). In that case j is good, and because d>3a exactly one such lift can occur in its support. The partial derivative of E_j through that one neighbor has uniformly bounded magnitude. If that neighbor is inside θ support: count and radial terms each cost <=60/(aε), at most5 angular pairs cost <=60*64/(aε)+192*2/a each (derivative of cosine in just this neighbor norm<=1/r_i<2/a). This sums to <=22000/(aε). If θ=0 outside its support and r<=λa then these derivatives vanish (χ flat), while in the outside χ taper only the χ derivative can contribute, <=1500/a <22000/(aε). Thus
 |∇_i φ_j| <= (30/η) *22000/(aε)
whenever χ_ij>0, including all inactive cases. This cross-derivative argument is precisely where the shortest-period restriction prevents multiple lifts of a label contributing to the derivative of the same φ_j; no unsupported arbitrary-period derivative claim.

Now ∇_i Φ_i can be nonzero only on U_i<1. There φ_i<1, hence E_i<η and i is good, and sum_j χ_ij<=6+η. For ∑ χ_ij φ_j in U_i use product rule, φ_j<=1, (D0) on derivative of χ, and sum χ times the cross derivative bound above. Together:
 |∇_i Φ_i| <= C_Φ A_i^(1/3),
 C_Φ=30[(30/η){125000/ε+1500 λ2 η^(2/3)+(6+η)22000/ε}
          +1500 λ2 η^(2/3)].
At U_i>=1 saturation gives zero. This explicit conservative constant is uniform in N, cell shape under d>3a, and local count. It is not a small numerical coefficient, and the estimate does not yet exploit that derivatives vanish at ideal geometry.

## 5. Smooth metric majorizer and derivative scaling

Let c=10+12Rε+285ε as raw local-premium metric, p0=a^-3. Define P_taper,i=sum_{j all off-origin}(1−θ_ij) P_ij, P_ij=2r^-3 u u^T. The raw metric q uses P_rem (all pairs not in E), and local onsite premium Γ from missing good slots/face weights. Previously proved q<=max(H,4A_i) and outside F has Γ=p0 c/2, P_rem=P_off-sharp. Now define
 q̃_i=max(H,A_i,λmax(P_taper,i)+p0 c/2+4A_i Φ_i).
Outside F, θ=0 for all sharp offshell pairs, so P_taper>=P_off-sharp (Loewner). Inside F, Φ_i=1, hence q̃>=max(H,4A_i)>=q. Thus q̃>=q everywhere, while q̃<=max(H,6A_i+p0 c/2). It is locally Lipschitz off collisions: max and largest symmetric eigenvalue preserve local Lipschitz regularity, smooth periodic finite-support terms, and the far tensor derivatives absolutely converge on compact subsets away from collisions.

Using |∇_i A_i|<=3 A_i^(4/3) and ||DP[w]||<=6|w| r^-4 (actual positive Hessian tensor), the product taper contributes at most 120(1+ε)/ε times the sum of r^-4, because |θ'|<=60/(aε), ||P||=2r^-3, and transition r<=a(1+ε). Thus diagonal derivative of the λmax term a.e. bounded by [6+120(1+ε)/ε] A_i^(4/3). Product 4 A_i Φ_i has derivative <=[12+4 C_Φ] A_i^(4/3). The scalar max and q̃>=A_i then give
 |∇_i q̃_i| <= C_q q̃_i^(4/3) a.e.,
 C_q=18+120(1+ε)/ε+4 C_Φ.
Own-image A/tensor terms have constant tagged derivative or zero cutoff support, as appropriate. This is a legitimate diagonal Lipschitz derivative estimate in FORCE's finite-cell scope, not a new target-dependent bound.

Since q̃>=q raw, the pointwise saturated force descent lemma with no global Bmax²D factor applies unchanged to the force built with q̃. The present result supplies smooth geometric dominance, mean defect weight and explicit derivative scaling. It does NOT yet show adequate divergence lower bound, control of active derivative loss by linear D with a useful coefficient, or collision-boundary IBP for the full saturated force. Although the smooth majorizer is locally Lipschitz and derivative scaling is available, one must still check weak derivatives and integrability, use physical trace A_phys rather than own-image A_i, and quantify divergence baseline/active derivative penalties. The constants here are conservative and likely large; no finite .35997 feasibility assertion, physical energy calculation, catalogue target or phase conclusion. Independent review of this entire majorization and derivative argument required before publication or applying it to a quantum bound.
