# Two-sided first-shell radial quadratic slack from the primary exceptional Bernstein certificate

Source-only proof, 2027-01-01. No catalogue row, target calculation, parameter scan, new optimization or finite energy claim. This extends the explicit full-short-edge quadratic lemma (SHA256 7643a8756a77c564de2007f8268bf28c1584a474aa46b9a75642023915ef1d64) to a two-sided radial band, using the *retained positive margins* of the primary right-cell Bernstein comparison. The fixed scale remains t in [4,5], not a new selected scale. The band is all 0<=s<=3/2, i.e. from zero out to sqrt(3/2)*a, chosen before any arithmetic for the simple right half-cell 0<=v<=1/2.

## Exact source

Same pinned primary openai/math commit a2bbc6fd79ca59f967fa6599169d1e688ca75185. Paths relative to lean/OAI/Analysis/Triangular:
- Signs/ExceptionalComparison.lean blob 1c515af25aba5a56aa55036d8ca2ee6016b3d167: frozenTaylor_affine, frozenTaylor_actual, exceptional_adjusted_nonneg (explicit b0,b1,b2,b3 and exact cubic Bernstein identity), exceptional_rational_comparison.
- Signs/Exceptional.lean blob 2b9c447f049d08023962882b241a908428808314: exceptionalValue, polytope_one, frozenTaylor.
- Signs/ExceptionalSign0.lean blob 5cd9496aa030a2afb3fe860b46d951a03ec85cd8; ExceptionalSign1.lean blob 61e207a8199d42d7cb9e503f69603952785a6fd7; ExceptionalSign2.lean blob 26a822148b3373eb3c4e552ad1f9e07d2a2b52df; ExceptionalSign3.lean blob 4f8cf2ac350baa7acceca9f7115b3aa59bb15ef1: four certified strict polynomial margins on ParameterPolytope and all tau in [0,1].
- Certificate/WaveIntervals.lean blob 0b896946c94fa990ef3bfe7cc6ad901693db78e0: scale=10^60, RI.Mem interval convention and QBox1_mem computed from exact wave derivative interval. QBox1=[324679254169772833783550212097129381956412425050047392902795,324679254169772833783550212097129381956421809538816682723955] divided by 10^60. In particular 0<Q(1)<1/3 by exact integers (upper*3<10^60).
- Signs/DeletedAccuracy.lean blob a0cf34ad7d0d27042553b04e2410b3dea3fd1d6d: deleted_accuracy for full actualJ and right cell (n=0,y=1), nearError=3/1000, including exact finite correction, tail and approximation error.
- Signs/GaussianDeleted.lean blob 8f4b5933ed8f76682f23e88b1dc3e7f9cdd0ac80: gaussian_deleted_right (Pade lower bound valid also at v=0).
- Signs/NearSigns.lean blob 6b991f3cb3e784d6d08e76ea9e7b9e48459cafd3: near_exceptional_deleted and explicit right-cell identity nearNode=1, nearDisplacement=+1.
- Basic.lean blob 0aa100fe19f4f25972904eed987233aa10f5199e and Construction/Normalization.lean blob 58632350cf08bd91eba7e1da906180f33f383872; use exact actualSchwartz_apply, gaussian_normalization, actualSchwartz_signs, actualSchwartz_node and Fourier relation, as in prior left-cell proof.

Research RIGIDITY.md blob 3d213c83ec7d72744a53bd8e9632aab6e00c03b5 at ba4097d528fdbd5b33915b72d8e44c676bd4b4eb, Eq(1)-(2) and same full-period neutralized Coulomb normalization including regular self.

## 1. Keep the strict primary Bernstein margins

As in the earlier proof let alpha=bt/pi with b=sqrt(3)/2, a=1/sqrt(b), h=17/50, Z=391/1000, z=1/(t-pi h), u=1/z. On [4,5], alpha>1, 0<z<=Z, u>29/10 and u<5. Set q=z/Z; since z>1/5 and Z<2/5, q>1/2 (and q<=1). Let Q=Q(1)>0, e=actualParameter(z) in the source ParameterPolytope, e[0]=z, e[1]=1. Use full J(s)=actualJ(side=0,z,hz,hzB,s), not separately named actualJ0 in FarSigns, and G(s)=gaussianG(z,s). The primary's interpolation gives exact value and derivative agreement at s=1.

For 1<=s<=3/2 put v=s-1 in [0,1/2], so the exceptional right cell (n=0,y=1) applies with tau=v. Put A=frozenTaylor(0,e,v), E=frozenTaylor(Z,e,v), B0=v², B1=v²+2Zv, B2=v²+4Zv+6Z². Since Z=391/1000<2/5, B2<=1/4+4(2/5)(1/2)+6(2/5)²=201/100, so use the exact Z instead: B2<=1/4+782/1000+6(391/1000)²=1,949,286/1,000,000<2. B0,B1<=B2. All are nonnegative. The same applies to B(v,z):=v²+4zv+6z², 0<B(v,z)<=B2<2.

The four strict, uniform primary inequalities are
  Q+vA > 46/1000,
  Q(v+Z)+(2B1 A+B0 E)/3 > 56/1000,
  Q(v+2Z)+(B2 A+2B1 E)/3 > 24/1000,
  Q(v+3Z)+B2 E > 27/1000.

In the primary adjusted Bernstein cubic, define (with d=3/1000)
  b0=v[Q+v(A-d)],
  b1=Q(v+Z)+(2B1(A-d)+B0(E-d))/3,
  b2=Q(v+2Z)+(B2(A-d)+2B1(E-d))/3,
  b3=Q(v+3Z)+B2(E-d).
The first gives b0>=0 including v=0; the correction inside its bracket is at most .0015. Since B0,B1,B2<2, the subtraction from each of b1,b2,b3's unadjusted certified margin is strictly less than 2d=.006. Hence b1>.050, b2>.018, b3>.021. Keep min .018 rather than simply noting nonnegativity as the source's final theorem does.

The exact Bernstein identity in exceptional_adjusted_nonneg is
  R:=Q(v+3z)+B(v,z)[(1-q)(A-d)+q(E-d)]
    = b0(1-q)^3+3b1 q(1-q)^2+3b2 q²(1-q)+b3 q³.
The latter three Bernstein weights sum to 1-(1-q)^3 >=7/8. Therefore R> (18/1000)*(7/8)=63/4000. Combining B(v,z)<2 yields R/B(v,z)>63/8000. No polynomial interval re-evaluation: the four source margins are themselves certified for every admissible parameter vector and all points in the cell.

By frozenTaylor_affine and frozenTaylor_actual,
  (1-q)A+qE = frozenTaylor(z,e,v) = -finiteTaylor(0,1,1,e,v).
Thus, writing F=finiteTaylor(0,1,1,e,v), the exact ratio is
  R/B(v,z) = Q(v+3z)/B(v,z) - F - d >63/8000.
The full deleted_accuracy bound yields deletedSecond(J,1,1+v)<F+d. Independently gaussian_deleted_right yields deletedSecond(G,1,1+v)>=Q(v+3z)/B(v,z), including the deleted limit at v=0. Hence
  deletedSecond(G,1,s)-deletedSecond(J,1,s)>63/8000,   1<=s<=3/2.
With exact first-shell tangency, this implies
  G(s)-J(s) >= (63/8000)(s-1)^2,
strict away from s=1.

## 2. Normalize and integrate with the same Coulomb energy

The actual direct-space Gaussian slack is exp(-pi h s)[G(s)-J(s)]/[Q z exp(u)] by the primary exact normalization, so on the right band
  g_t(s)-f_t(a sqrt(s),0)
   >= (63/8000)(u/Q) exp(-u-pi h s)(s-1)^2.
The pinned QBox1 upper gives 1/Q>3. Also u>29/10 by the prior exact pi<22/7 bound; and u+pi h s=t+pi h(s-1)<=5+pi h/2<6. From euler's number e<11/4 (factorial-series bound used in the prior proof), e^6<(11/4)^6=1771561/4096<440. Therefore
  slack >= [63*87/(8000*10*440)] (s-1)^2
        = [5481/35,200,000] (s-1)^2 =: c_R (s-1)^2.
For 0<=s<=1, the earlier independently reviewed full short-edge result gives the stronger coefficient 29/9600 > c_R, on this exact same scale interval and normalized construction. For s>3/2 retain the original nonnegative global slack, without claiming a radial penalty there. So one common bound c_R (s-1)^2 holds for the entire 0<=s<=3/2 band. This is a simultaneous two-sided bound in the same minorant, not addition of two separately paid energy defects.

Let T_2=N^(-1)sum over every label and every off-origin lift with s<=3/2 of (s-1)^2. As in RIGIDITY Eq(1), discarded terms and Fourier remainder are nonnegative, giving l(t)>=c_R T_2 for every t in [4,5]. Eq(2) and nonnegative l(t) on the full scale axis give
  2a sqrt(pi) D >= c_R T_2 / sqrt(5).
Using 2a sqrt(pi)<4 and sqrt(5)<9/4 as in the earlier proof,
  T_2 <= (316,800,000/5481) D <= 58,000D,
strict last inequality for D>0, and T_2=0 for D=0. All off-origin translates including nonzero images of self count; once again no minimum separation, regularity, commensurate lattice cell or measurable selection of minorants needed. The old stronger short-only estimate S<=2980D is kept independently for estimates where only the short side is relevant.

## 3. Scope and usefulness

This explicitly quantitative two-sided near-shell radial deviation control is different from tuning the left-shortfall constant. It covers a fixed whole first-shell radial interval up to sqrt(3/2)*a. Since (r/a-1)^2=(s-1)^2/(sqrt(s)+1)^2<= (s-1)^2, it also charges squared deviations in the actual length. In particular it supplies the previously unavailable explicit coefficient for slightly long edges in a supported near-shell graph, without a high-t asymptotic curvature bound, a threshold-dependent hard tag count or new interval computations. The coefficient is still substantial (about 5.8e4), and this contains no information by itself about absent neighbors or their orientation. A local fourfold star or missing neighbors cannot be made sixfold by controlling existing edge lengths alone. The next genuine mathematical input remains a weighted occupation/angle/triangle compatibility estimate for the retained signed graph, using both this two-sided radial charge and existing Gaussian occupation controls without graph-ball exceptional-count amplification. No phase theorem, stronger finite energy row or target arithmetic.
