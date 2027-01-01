# Six-neighbor occupation and weighted angular gap compatibility from explicit radial charges

Source-only analysis, 2027-01-01. No catalogue target, energy computation, parameter optimization or finite record. Uses the independently verified/published direct shortfall (SHA7643a8756a77c564de2007f8268bf28c1584a474aa46b9a75642023915ef1d64), two-sided radial slack (SHA7654b80c4f0d973ecfa3e4c321165ac9106454a44d84f4d941722b63597bd560), soft weighted incidence (SHA6cbdcb1f2c4113b6c6eaca090abf5f06b3adbf4ab5043396d0e14a617b5aeafa), variable disks (SHA520acd60f3a56bde28aeb4b542a78e4e7a18954ab3d0470987fc18b236dceb8d), arbitrary-subset Gaussian integrated estimate (SHAe7597fe8252827fd576a6261dff27322764f35c7ecac742576389924814da123), and the existing fixed generic contrast proof (SHAb85b758f28ce114f84407d1823fd2a4f6ed9760259d0bde038e0e2463325dbf0). Their pinned source is RIGIDITY.md Git3d213c83ec7d72744a53bd8e9632aab6e00c03b5 at ba4097d528fdbd5b33915b72d8e44c676bd4b4eb; including regular self, density-one periodic geometry, all nonzero lifts. No new numerical checks are needed.

Let a be triangular spacing and s_ij=|x_i-x_j|²/a². Let D=w(X)-w(A)>=0. From the source-pinned primary lemmas,
  S = N^-1 sum_i sum_{j off origin}(1-s_ij)_+² <=2980D,
  T2= N^-1 sum_i sum_{j off origin, s_ij<=3/2}(s_ij-1)² <=58000D.
Fix the **same** previous generic annulus outer radius λ=6/5 and scale interval J=[3,301/100], |J|=1/100; now count ALL neighbors with 0<r<=λ a, not merely a retained annulus, and no inner threshold. Thus λ²=36/25<3/2. Let n_i be this count, and let E_i=sum_{j counted}(s_ij-1)². Its mean<=T2. The Gaussian contrast below uses a fixed physical count independent of scale t. All counts include distinct lifts, even repeated labels, and are finite.

## 1. At least six neighbors outside an explicit linear-D fraction

For t in J set c_t=exp(-tλ²), φ_t(s)=exp(-ts)(exp(-ts)-c_t) and Z_i(t)=y_i(2t)-c_t y_i(t)=sum_j φ_t(s_ij). Every s>=λ² contributes nonpositive, including exactly zero at the endpoint. On 0<=s<=λ², φ_t is nonnegative and |φ_t'|=t exp(-ts)|2exp(-ts)-c_t|<=2t<7. Consequently if n_i<=5 then
  Z_i(t) <= n_i φ_t(1)+7 sum_{counted j}|s_ij-1|
          <=5 φ_t(1)+7 sqrt(5 E_i).

For the triangular lattice the earlier shell estimate 0<=m(t)-6e^-t<=64 e^-3t on t>=3 gives
  M(t):=m(2t)-c_t m(t) >=6 φ_t(1)-64 exp[-t(λ²+3)].
The previous fixed exact rational generic proof (same t0=3,t1=3.01, same λ=1.2) established 6e^(-2t1)(1-e^(-t0(λ²-1)))>10683/10^6 and 64e^(-t0(λ²+3))<106/10^6. No reliance on its hard retained cutoff or close-tag coefficient. Therefore on this entire interval
  φ_t(1)-64 exp[-t(λ²+3)] >10683/(6*10^6)-106/10^6 >1/1000=:g.
All estimates are signed correctly: the positive triangular remainder at 2t is dropped, the negative remainder at t is bounded below.

Let B={i:n_i<=5}, p=|B|/N and e_B(t)=N^-1 sum_{i in B}(y_i(t)-m(t)). Then
  p g <= -e_B(2t)+c_t e_B(t)+7 sqrt(5 p T2),
using Cauchy across the deficient set for E_i. Integrate this inequality over the *whole fixed* J. The arbitrary-subset integrated lemma gives |integral f e_B|<=alpha_f D+beta_f sqrt(pD), where C=2a sqrt(pi), alpha_f=3 C sup sqrt(t) f(t), beta_f²=2C integral f²(1+m(t))sqrt(t)dt. For the first term use f2=(1/2)1_{2J} after substitution u=2t; for the second use f=c_t 1_J and bound its alpha,beta by those for f1=1_J (important: not an unjustified inequality between absolute integrals of differently weighted signed functions). Write alpha_j,beta_j for the latter explicit f1,f2 norms. Their finiteness and elementary direct bounds follow from m(t)<=4/t+2sqrt(pi)/sqrt(t) in previous subset lemma. Hence
  eta p <= (alpha1+alpha2) D + [beta1+beta2+7|J|sqrt(5*58000)] sqrt(pD),
  eta=g|J|=1/100000.
Define K6=K(alpha1+alpha2,beta1+beta2+7|J|sqrt(290000),eta), where
  K(A,B,eta)=((B+sqrt(B²+4 eta A))/(2 eta))².
Then p<=K6 D (if D=0, p=0 directly). This is an explicit six-neighbor occupancy estimate for the fixed radius λa, with the outer tail suppressed by signed contrast rather than by positive packing. Unlike the preceding five-neighbor result it requires neither hard close thinning nor a separate K_close charge. Its sufficient K6 may still be large; no finite material gate is asserted.

## 2. A local squared angular-deficit estimate

Take any center i and a selected cyclic list of n>=3 distinct off-origin lifts j_1,...,j_n within λa. Let r_j=|x_j-x_i|/a, θ_j in [0,2pi] the consecutive angular gaps in cyclic order including the wrap, summing to 2pi. Even coincident directions are permitted (gap zero). Put h_j=(pi/3-θ_j)_+, Delta_j=|r_j-1|<=|s_ij-1|.

For a consecutive chord between j and k with angle θ_j<pi/3, the normalized chord length d_jk=|x_j-x_k|/a satisfies
  d_jk <=2 sin(θ_j/2)+Delta_j+Delta_k
by moving the two endpoints radially to the unit circle, then the triangle inequality. On [0,pi/3], derivative of 2sin(θ/2) is at least sqrt(3)/2. Thus
  (sqrt(3)/2) h_j <=1-2sin(θ_j/2)
                  <= (1-d_jk)_+ +Delta_j+Delta_k.
Because (1-d_jk)_+ <= (1-d_jk²)_+ = (1-s_jk)_+, squaring and using (x+y+z)²<=3(x²+y²+z²) gives
  h_j² <=4[(1-s_jk)_+²+(s_ij-1)²+(s_ik-1)²].
For θ_j>=pi/3 the same inequality is trivial since h_j=0. Summing over the selected cyclic list,
  sum_j h_j² <=4 sum_{consecutive chords}(1-s_jk)_+²
                +8 sum_{selected j}(s_ij-1)².                  (A)
Every selected radial edge is counted twice; no approximate trigonometric inversion or angular patch propagation.

## 3. Weighted reverse chord incidence has a constant, not a hard packing count

At each center give the variable disk from the earlier lemma: σ=39/40 fixed, h0=σa/2, h_i=min(h0,r_min,i/2) where r_min,i is its actual minimum lift separation (length, not normalized). Define w_i=(h_i/h0)² and omega_i=1-w_i. The disks for all lifts have disjoint interiors. The full shortfall bound gives bar omega<=S/[4σ²(1-σ²)]. For a deterministic selected cyclic list at each center, each **ordered** chord (j,k) occurs at most once per center if n>=3. All its contributing centers are within λa of the lift x_j. Their disjoint disks lie in radius λa+h0 about x_j, hence their total center weight is at most
  Cpack=(1+2λ/σ)²=(45/13)²=2025/169.
Translation orbit reversal in the periodic lift yields
  N^-1 sum_i w_i sum_{selected cyclic chords}(1-s_jk)_+² <= Cpack S.
Indeed write the double count by a period of first chord endpoints j, all physical lifts k != j, and all possible center lifts i which chose that directed chord. For each fixed j,k the center sum <=Cpack above. Periodicity gives identical orbit weights; own-image chords are included and different lifted coordinates are distinguished. The entire short-chord sum is positive, and finite range (chord length<a when it contributes), so the count is exact. Alternatively sum in growing squares, where only O(boundary) terms within the fixed finite interaction range are changed, and pass to the per-label mean. No shortest-cell condition. The radial sum in (A), averaged with w_i<=1, is <=T2. Set
  R_ang=4 Cpack S+8 T2.
Then for *any* deterministic selected cyclic rule on any subset of centers with n>=3,
  N^-1 sum_i w_i sum_{chosen cyclic gaps} h_j² <= R_ang.          (B)
Selection may be configuration-dependent; all sums are pointwise, and the bound follows from literal positive incidences rather than differentiating the selections.

## 4. Weighted six-angle mean-square and excess degree

On centers with n_i>=6, choose six neighbors with the six smallest keys (s_ij, displacement x-coordinate, displacement y-coordinate) in lex order, then sort by polar angle on [0,2pi), breaking same-angle ties with the same key. The list is unique because distinct lifts have distinct displacement vectors; orientation axes are fixed and the rule is translation equivariant. Each finite local count and selection is a measurable function of the configuration, including ties via this closed rule. There are countably many possible lifts; a finite neighborhood contains only finitely many, so the rule is Borel by elementary countable comparisons. For a six-element list, sum(θ_j-pi/3)=0. The sum of positive deviations equals sum h_j. If not all gaps are exact, at most five deficits are nonzero (some positive deviation is necessary); hence
  sum_j(θ_j-pi/3)² <=sum h_j²+(sum h_j)² <=6 sum h_j².
This trivially also holds in the all-zero case. By (B), the weighted angular mean-square (zero on centers with n_i<6) obeys
  N^-1 sum_{n_i>=6} w_i sum_{six gaps}(θ_j-pi/3)²
      <=6 R_ang=24 Cpack S+48 T2
      <=[24 Cpack*2980+48*58000]D.                              (C)
In particular on exact-six centers this is the actual full angular-star gap list; extra-neighbor centers are separately controlled next.

For all n_i>=7, use the *entire* cyclic list, same angle tie rule (not just the six selected). Since sum gaps=2pi,
  sum h_j >=(n_i-6)pi/3,
  sum h_j² >=pi²(n_i-6)²/(9 n_i) >=pi²(n_i-6)/63,
the last because (n_i-6)/n_i>=1/7. This handles not just the flag of seven or more but unbounded excess degree in clusters. By (B) again,
  N^-1 sum_i w_i(n_i-6)_+ <=(63/pi²) R_ang.                    (D)
For unweighted actual excess, since n_i=d_i(λa), apply the separately proved weighted incidence bound:
  N^-1 sum_i omega_i(n_i-6)_+ <=49 bar omega+392 S.
Combining,
  N^-1 sum_i (n_i-6)_+ <=(63/pi²)R_ang +49 bar omega+392 S.      (E)
Thus actual mean |n_i-6| and probability of failure of exact six are controlled by explicit linear D, using mean (6-n_i)_+ <=6p<=6K6D for the missing side, plus (E) for the excess. For the weighted angular error no degree multiplication of a hard exceptional set is used. If an unweighted six-angle MSE is desired for selected-six lists, use the bound sum(θ_j-pi/3)²<= (2pi)² on any six nonnegative angles summing to 2pi (indeed sum θ_j²<=4pi², subtract six*(pi/3)²), and pay at most 4pi² bar omega to remove w. This also avoids a hard threshold.

## 5. Scope and next genuine mathematical goal

This establishes quantitative local angular/occupation compatibility, with genuine six-neighbor occupancy, controlled overdegree, and actual squared angular gaps. It improves the earlier five-neighbor contrast and does not assert six only from existing short/long radial cost. In fact absent neighbors locally do not create radial slack; the separate two-scale signed contrast and arbitrary-subset estimate are essential. The constants are explicit and not optimized; especially K6 can still be large and does not guarantee finite energy improvement. All statements are pointwise in each distinct periodic config and survive state averaging.

It does NOT yet prove topology of neighboring stars, global common orientation, a uniform signed Hessian form bound on the retained graph, or long-range crystallization. For those one needs consistency of adjacent six-star directions and controlled triangle/patch overlap, ideally in squared-angle weights. A missing shared chord can still disrupt a global lattice-coordinate development, and assigning ideal signed cancellations solely from individual angular closeness is not already justified. This lemma provides the local data to attempt that next step. The weights and neighbor selections here occur only in pointwise geometric/quadratic inequalities, not as derivatives of an integration-by-parts test field. No new finite gate, phase or record claimed.
