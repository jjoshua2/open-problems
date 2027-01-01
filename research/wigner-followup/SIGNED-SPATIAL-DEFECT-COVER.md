# Adjacent six-star signed-shell patches with spatial defect covering (no graph-ball defect amplification)

Source-only analytic transfer, 2027-01-01. No target/cell arithmetic, catalogue search or finite energy claim. Depends on exact RIGIDITY/FORCE setting and the independently verified signed nearest-shell ideal inequality (SHA36cd2956001293233df610fd41730db0d7e29934ec38fdd462a5a0a8c915f049): triangular nearest-shell signed Hessian form has upper 10a^-3 sum |b_i|², i.e. factor 5/3 of the ideal nearest-shell inverse-cube trace A_near=6a^-3. Also uses earlier signed regular patch algebra (SHA83386d8b566f4f8d9d2bac888429402016d76e5dfac6d3f7950f7b0669a07224), newly certified six-neighbor/MSE lemma (SHA56cb77495a8632c4e4d5f45495ab824a1799737d9beb25c5472575188a04264b), primary short/two-sided radial charge (SHA7643a8756a77c564de2007f8268bf28c1584a474aa46b9a75642023915ef1d64 and 7654b80c4f0d973ecfa3e4c321165ac9106454a44d84f4d941722b63597bd560), and geometric weighted incidence (SHA6cbdcb1f2c4113b6c6eaca090abf5f06b3adbf4ab5043396d0e14a617b5aeafa). The new contribution removes the hard *graph-ball propagation of bad labels* and its exponential degree charge: replace it by direct Euclidean covering of spatially local patch defects and complete positive shortfall incidence. It still uses a hard local tolerance to admit coherent patches. It does not assert a completely smooth retained graph has the ideal signed bound.

## 1. Actual graph and defect weights

Density-one periodic lift X of N distinct points, a triangular nearest spacing, s_ij=|x_i-x_j|²/a² (exclude only origin, include every other lift). Fixed λ=6/5, graph has an undirected physical edge for every distance r<=λa. Its degrees are precisely n_i in the new occupancy theorem. Let
  S=N^-1 sum directed (1-s_ij)_+²<=2980D;
  T2=N^-1 sum directed, s_ij<=3/2, (s_ij-1)²<=58000D;
  B_deg=mean |n_i-6|;
  A6=mean over n_i>=6 of sum of squared angular-gap errors of six deterministically selected neighbors (unweighted version of new theorem; zero otherwise).
These are all explicit linear-D charges from the preceding lemmas. On n_i=6 the selected neighbors are the whole graph star. In what follows coefficients multiplying B_deg,T2,A6 and S are kept separately to allow sharper future estimates without changing the proof.

Choose integer R>=1 and L=4R+2, and ε>0 satisfying
  ε<1/10, 5 L ε<pi/6,
  2 ε[L+(5/2)L(L+1)]<1-ε.
These permit any fixed R and sufficiently small ε; no target-dependent optimization. Call a point locally regular when n_i=6, each of its six actual distances lies in [a(1-ε),a(1+ε)] and each cyclic angular gap differs from pi/3 by at most ε. Otherwise call it bad. Its minimum separation from every other lift is at least a(1-ε), because all graph edges satisfy this bound and all remaining distances are >λa (for locally regular sites only). A failure of the radial tolerance charges at least ε² in the corresponding (s-1)², since |s-1|=|r/a-1|(r/a+1)>=|r/a-1|. A failure of angle tolerance charges at least ε² in the actual six-star angular error. Therefore
  p_bad<=B_deg+(T2+A6)/ε².                                      (1)
No hard K_epsilon regularity theorem or high-scale three-moment estimate is used.

## 2. Common adjacent star direction and exact local triangular chart

In the graph, suppose all vertices in the ball of graph radius l<=L about a root are locally regular. We use graph balls only to construct **local charts**, not to propagate bad-set cardinalities. At each intermediate vertex, the incoming edge reversed is one of the six actual star directions; this is the shared edge of two stars. Starting from the root frame fixed by one outgoing edge, directions in cyclic order approximate the six ideal triangular directions with angle error at most 5ε at the root (sum of at most five cyclic gap errors). At depth k along any chosen path, each direction differs from its ideal global-frame candidate by at most 5(k+1)ε: the incoming reversed edge already has its expected ideal direction with error <=5kε, and the other cyclic increments add at most 5ε. Inductively each star has a bijection from its six outgoing directions to the same six global-frame ideal directions, because error <=5Lε<pi/6 when edges of paths of length<=L are assigned; the closest ideal direction is unique. This is a statement about all traversed edges, not the direction of a sixth neighbor which was never selected.

An actual path of n<=l steps is assigned an ideal triangular lattice endpoint by summing its matched ideal nearest vectors. Using error in the k-th step <=5kε for 1<=k<=n, and distance error <=aε, its physical endpoint differs from root plus the ideal endpoint by at most aε[n+(5/2)n(n+1)]<=a E_L. For any ideal endpoint reached by two actual paths, identical physical endpoints cannot have distinct ideal labels: their mismatch would require two distinct ideal positions (minimum separation a) within 2a E_L<a. Conversely different locally regular physical endpoints cannot share an ideal label, since their separation is at least a(1-ε)>2a E_L. Thus path independence and injectivity hold for all paths within the stated radius. Surjectivity: every ideal path of length<=l can be followed using the unique actual outgoing direction at each intermediate vertex (regularity out to depth l guarantees the next edge exists), producing the ideal label. Hence the actual graph ball corresponds bijectively to the ideal triangular ball. To verify every edge among sites of depth<=l-1, append one edge to a selected path of length<=l-1 and apply the same label consistency. Conversely any ideal neighboring pair among these sites is realized by appending the unique actual direction and using endpoint injectivity. This establishes shared triangles/chords and all internal graph edges through radius l-1, without assuming consistency of different local path choices or an ideal polygon topology. Outer boundary edges beyond verified depth are not asserted.

The argument is on the periodic lift, not a quotient with collapsed labels. Different translates of the same label remain distinct geometric vertices. Displacements b_i below are periodic, so any own-image edge has b_i-b_j=0. Directions are assigned separately in each local root frame; rotating the ideal chart preserves the exact signed ideal inequality. No common global crystal orientation assumption is made.

## 3. Signed upper on each actual chart, with explicit boundary and angle errors

Put p0=a^-3, H_e=r^-3(3u_e u_e^T-I), P_e=2r^-3 u_e u_e^T. For a bounded periodic displacement |b_i|<=B, define h_e=(b_i-b_j)^T H_e(b_i-b_j) and q_e=(b_i-b_j)^T P_e(b_i-b_j)>=h_e. Let a root admit a chart through depth R+1. On internal edges of its B_R patch, replace H_e by the corresponding ideal edge matrix; with actual/ideal directions u,v,
  ||H_e-H_e^ideal|| <=p0 Δ,
  Δ=6ε/(1-ε)^4+15L ε,
because the scalar inverse-cube difference is <=3ε/(1-ε)^4 times the norm 2, and ||uu^T-vv^T||<=|angular error|<=5Lε. Internal degree is <=6, hence sum_internal |b_i-b_j|²<=12 sum_patch |b_i|².

Extend the chart's b_i by zero outside its ideal triangular B_R ball. The ideal full signed form is <=10p0 sum_patch |b_i|² by the existing sharp lattice proof, equivalently a sufficiently large padded ideal periodic cell. Subtracting the full ideal missing-boundary edge contributions costs at most p0 d_missing(i)|b_i|², because H_e^ideal>=-p0 I; no unsigned bound is used for interior edges. Therefore
  sum_internal actual h_e <=p0 [(10+12Δ) sum_patch |b_i|²
                                 +sum_patch d_missing(i)|b_i|²].    (2)

## 4. Spatially covered patch roots; exact multiplicities and defect accounting

Let G be roots with no bad lift in the closed Euclidean ball of radius λ(3R+1)a. Their entire graph ball of radius 3R+1 is regular, since each graph edge has length<=λa. For every G root sum (2) on B_R. Define F as all roots with a bad lift in the closed Euclidean ball of radius λ(4R+1)a, including the root itself if bad. A root outside F is spatially deep-good. Root membership is defined by actual Euclidean distance, not via hard recursive graph-ball deletion. G and F are periodic measurable sets.

The exact ideal B_R cardinality M=1+3R(R+1), neighbor intersection cardinality J=M-(2R+1)=3R²+R, and total missing degree 12R+6 are as in the previous chart lemma (axial coordinates max(|m|,|n|,|m+n|)<=R). Every actual vertex belonging to any G patch has a regular graph ball of radius 2R+1 by extending paths through its patch center; its candidate centers containing it are at most the M ideal chart positions. The sum of their missing-boundary coefficients at the vertex is <=12R+6, as the signed patch boundary coefficient is nonnegative and the complete ideal center list has that sum. Every actual graph edge has patch multiplicity W_e<=J: if any G patch contains it, develop the local regular ball of radius 2R+1 from its endpoint and count the ideal candidate intersection. If no G patch contains it the inequality is immediate. If one endpoint is outside F, that endpoint's local graph ball of radius R+1 is regular; its J candidate centers in the ideal neighboring-ball intersection exist by the exact chart. Each such candidate center is at most R graph steps and hence R λa from the deep endpoint. Any bad lift within λ(3R+1)a of that center would be within λ(4R+1)a of the deep endpoint, contradicting its membership outside F. Consequently all J center candidates are G and the edge has W_e=J. All required chart depths <=L, and all exact edge incidences are counted in the periodic lift. These observations establish the entire shared-triangle matching used in the patch averaging.

Exact summation over one period of patch roots and reversing incidences (all translated center lifts counted) therefore gives
  J sum_all graph edges h_e
  = sum_G sum_internal h_e +sum_all edges (J-W_e)h_e.
Residual coefficients are nonnegative and vanish when either endpoint is outside F. Bound only residual h_e by q_e. Dividing by J yields
  N^-1 sum_all graph edges h_e
   <= p0 c_{R,ε} mean |b_i|² + N^-1 sum_edges incident to F q_e,
  c_{R,ε}=[(10+12Δ)M+12R+6]/J.                                (3)
This is the previous signed patch algebra with **new local radial/angle/degree defect definition and spatial covering**, not a claim that any arbitrary graph has the ideal signed cancellation.

The new key cost reduction: split F into bad roots and locally regular roots. Locally regular roots have mutually disjoint disks of radius a(1-ε)/2, even inside a cluster, since their separation from every lift is at least a(1-ε). For each fixed bad lift x, all locally regular centers within λ(4R+1)a of x have these disks inside radius λ(4R+1)a+a(1-ε)/2 about x. Thus their number is <=[1+2λ(4R+1)/(1-ε)]². Reverse this literal finite-range periodic incidence (or take the limit in growing physical boxes). It gives
  p_F<=C_R p_bad,
  C_R=1+[1+2λ(4R+1)/(1-ε)]².                                (4)
This is polynomial in R; there is **no** factor 6^(4R) or assumption that a bad site has uniformly bounded graph degree.

For any Q graph edge not required to be good, q_e<=8 r^-3 B². The graph now includes arbitrarily short edges, so a global lower edge-radius pmax would be invalid. To retain a uniformly bounded signed-shell statement, apply (3) to the **restricted near-shell form** E_sh={all edges in [a(1-ε),a(1+ε)]}. On each locally regular chart, all its graph edges lie in E_sh, so charts and signed patch proof are unchanged. For the residual sum restrict to E_sh; W_e is the same chart multiplicity, and the deep-good full coverage argument still applies. This yields (3) for E_sh only, with residual edges incident to F within E_sh, and pmax=a^-3(1-ε)^-3. The remaining edges must be treated separately with the previously valid positive P or another separately proven estimate; never substitute pmax for their singular short-distance values.

Apply the published arbitrary-weight incidence inequality with omega_i=1_F and full graph radius λa:
  N^-1 sum_{i in F} n_i <=49 p_F+392 S.
Each unordered restricted shell edge incident to F is counted at least once in this directed weighted sum. Thus the complete near-shell result is
  Q_sh:=N^-1 sum_{e in E_sh unordered} h_e
   <= p0 c_{R,ε} mean |b_i|²
       +8 pmax B² {49 C_R [B_deg+(T2+A6)/ε²]+392 S}.           (5)
This is explicit and linear in actual radial, angular and degree defects, with polynomial spatial localization cost and no previous propagated K_deg. The singular offshell part is intentionally not claimed. One may add that remaining form to the RHS exactly, or bound it by its positive P form where applicable.

## 5. Limits and scientific meaning

As R tends to infinity while ε R² tends to zero, the chart conditions and Δ->0 hold, M/J->1, (12R+6)/J->0, and hence c_{R,ε}->10. Dividing by the ideal nearest-shell radial trace 6p0, the leading signed-shell factor tends to 5/3. This is an explicit finite-R inequality with defects, not a uniform limit in D obtained by ignoring costs. The defect coefficient grows polynomially via C_R and 1/ε², so a proof for finite D must retain it. The new six-occupation K6 may itself be very large, and any real force bound also needs the offshell contribution, signed effective metric, derivative and Taylor path terms. No finite materiality or physical record follows yet.

This does not establish long-range orientation or a wholly smooth retained graph estimate. It uses hard *local* star thresholds as chart admissibility, but the old costly hard graph-ball propagation of bad sites has been eliminated and replaced by direct Euclidean covering plus the complete-shortfall incidence. The graph balls are internal chart construction only. No discontinuous graph selection, weight or disk radius is differentiated; (5) is a pointwise signed quadratic-form bound of the original already chosen bounded displacement field and can be used as such in a separately justified smooth integration-by-parts argument. A sharper smooth weighted localization would be a distinct next problem, not established here.
