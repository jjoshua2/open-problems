# Wigner combined coefficient: global direct diagonal derivative obstruction and locally adaptive profile recovery, 2027-01-02

Source-only, no target arithmetic. Latest proved half-quintic note106cc98601f47dce5fa225220776f7cf3cfbca4a7c44b13b27b6c820fc023259 and joint per-pair gap envelope471367fd16152397ba230b1f05c042e1035c4b22ab5ec3f1e1256ca880d6a7d1 improve direct inner; weighted raw-J proof independentPASS ceacec999… . Full displayed C_eff is separate baseline u + premium derivatives + trace d/r outer and inner + raw-J. Here even the now improved **global direct outer and diagonal-inner envelope alone** remains far too large; all other losses, including joint pair term, are zero for the veto. This is not obstruction to actual signed derivative or physics.

## 1. Fused-scale direct diagonal cost and uniform profile lower obstruction
For d_j=∫ f_w Σh, ℓ_j=∫μ Σh and capped j, direct diagonal derivative sum over other-label lifts (own constant) obeys
|∇_j d_j| ≤ 2√(ℓ_j H Cγ,2), Cγ,2=∫ f_w²/μ sup_{r≥r*}r³γ_t.
Proof: joint Cauchy with exact ∥∇h∥=2√(hγ), Σγ≤H sup, count d local direct energy once, integrate; Σℓ_j=2ND_d. Thus replaces Cγ,w K0 by Cγ,2 for outer and diagonal-inner just as fused offdiag. For any scalar mask χ with normalized transition s, C=χ P, S=C⁴, let α_max=sup_s 4χ(s)²|χ_s′(s)|; derivative ≤C α_max/Δ. The outer weighted Ag−BJSg norm and diagonal-inner term together give displayed coefficient
C_d,out^*= (2α_max/Δ)(|A|+6BH)√(8LH Cγ,2).
This follows directly from ∥Cg∥ etc ≤2√(LND), restricted J≤4H, diagonal≤2H, projected direct derivative norm²≤8NH Cγ,2 D_d. With t≤A m, L≥2H, Δ≤g,
C_d,out^*/t ≥ (8α_max)H/(m g)√Cγ,2.
Existing half-quintic bound α_max≤15/4 is the **chosen sufficient envelope**; set α_display=15/4 exactly in the displayed coefficient. Ratio lower 30H/(mg)√Cγ,2. More generally every absolutely continuous decreasing profile from1→0 satisfies ∫_0^1 4χ²|χ_s′| ds=4/3 by derivative χ³, hence its chosen uniform derivative envelope α_display≥4/3. Even theoretically best uniform shape ratio≥(32/3)H/(mg)√Cγ,2. This reasoning does *not* lower-bound the actual derivative cost where g or local defect may vanish, only any coefficient using this single global profile multiplier times unweighted moment.

Same exact generic domain and source lower for fused Cγ,2 from note6c5649d8f5e0437a84a5b4039c7bae567671ad7356119381eab8440c19edc258. t_min>12/5 and previous fixed/flattened linear field zero-loss imply H∈[7.8,16], λ∈(0,.1), g positive; m=min(H,T)≤9. Q_D contact lower sup γ≥729 h_t(r*)/(64a²H), h_t≥¾ exp(−s0t) t≥8. Then
Cγ,2 > (5/6)²(21/20)(7/4)(3/4)(729/64)(6/7)/H · (14/5)e^-8k(8/k+1/k²), k=s0+2λ.
Same rational outward rectangle bounds as earlier. For α_display=15/4, exact code:
```python
from fractions import Fraction as F
from math import isqrt
S=10**6
def cbrt(n):
 lo=0;hi=1<<((n.bit_length()+2)//3)
 while lo<hi:
  m=(lo+hi+1)//2
  if m**3<=n:lo=m
  else:hi=m-1
 return lo
def root(q,d):
 n=q.numerator*S**d//q.denominator
 v=isqrt(n) if d==2 else cbrt(n)
 return F(v,S),F(v+1,S)
def inv23(q):return root(q**-2,3)
def inv32(q):return root(q**-3,2)
T=F(4429,500)
cnt=zero=bad=0;worst=None;wp=None
for i in range(78,160):
 H0=F(i,10);H1=F(i+1,10)
 shi=inv23(H0)[1]*F(20,23)
 ylo=inv23(H1+1)[0]
 mhi=min(H1,F(9))
 for j in range(50):
  l0=F(j,500);l1=F(j+1,500)
  g=inv32(ylo+F(23,20)*l0)[1]-T*inv32(1+l1)[0]
  cnt+=1
  if g<=0:zero+=1;continue
  k=shi+2*l1
  assert 0<k<8
  exp=(1-k/F(8))**64
  C=F(5,6)**2*F(21,20)*F(7,4)*F(3,4)*F(729,64)*F(6,7)/H1*F(14,5)*exp*(8/k+1/k**2)
  K=F(1)
  R=900*H0**2/mhi**2*C/(g*g)
  if worst is None or R<worst:worst,wp=R,(i,j,g,k)
  if R<=F(100,7)**2:bad+=1
assert (cnt,zero,bad)==(4100,1860,0)
assert worst>F(100,7)**2
print(cnt,zero,cnt-zero,bad,wp[:2],worst.numerator//worst.denominator)
print('g',wp[2],'k',wp[3])
```
Actual generic 4100/1860/2240/0, minimum squared lower floor2338, worst159,0, g upper4084328497/500000000, k upper651/4600. Required squared ratio10000/49≈204.1. Repeat with optimizer-independent uniform shape lower α_display≥4/3, only squared coefficient 900→1024/9:
```python
from fractions import Fraction as F
from math import isqrt
S=10**6
def cbrt(n):
 lo=0;hi=1<<((n.bit_length()+2)//3)
 while lo<hi:
  m=(lo+hi+1)//2
  if m**3<=n:lo=m
  else:hi=m-1
 return lo
def root(q,d):
 n=q.numerator*S**d//q.denominator
 v=isqrt(n) if d==2 else cbrt(n)
 return F(v,S),F(v+1,S)
def inv23(q):return root(q**-2,3)
def inv32(q):return root(q**-3,2)
T=F(4429,500)
cnt=zero=bad=0;worst=None;wp=None
for i in range(78,160):
 H0=F(i,10);H1=F(i+1,10)
 shi=inv23(H0)[1]*F(20,23)
 ylo=inv23(H1+1)[0]
 mhi=min(H1,F(9))
 for j in range(50):
  l0=F(j,500);l1=F(j+1,500)
  g=inv32(ylo+F(23,20)*l0)[1]-T*inv32(1+l1)[0]
  cnt+=1
  if g<=0:zero+=1;continue
  k=shi+2*l1
  assert 0<k<8
  exp=(1-k/F(8))**64
  C=F(5,6)**2*F(21,20)*F(7,4)*F(3,4)*F(729,64)*F(6,7)/H1*F(14,5)*exp*(8/k+1/k**2)
  K=F(1)
  R=F(1024,9)*H0**2/mhi**2*C/(g*g)
  if worst is None or R<worst:worst,wp=R,(i,j,g,k)
  if R<=F(100,7)**2:bad+=1
assert (cnt,zero,bad)==(4100,1860,0)
assert worst>F(100,7)**2
print(cnt,zero,cnt-zero,bad,wp[:2],worst.numerator//worst.denominator)
print('g',wp[2],'k',wp[3])
```
Actual same counts, zero violations, minimum squared floor295, same worst. Therefore improving offdiag pair/triangle, half quintic, fused scale, flattening linear field or just optimal *uniform* cutoff shape does not cure this displayed direct outer envelope. Its actual sign and local support may permit smaller estimates.

## 2. Joint local radius also improves diagonal derivative, and profile can adapt mathematically
Use actual Gap(R,λ)>d_j to derive radius lower R(d_j) by previous proved source gap. Since d_j nonnegative sum, all incident other-label lifts satisfy this stronger radius on transition. Then exact same diagonal Cauchy gives |∇ d_j|≤2√(ℓ_j H Cγ,2(R(d_j))), where Cγ,2(R)=∫ f_w²/μ sup_{r≥max(R,r*)}r³γ_t. Define G(d)=√Cγ,2(R(d)) or any finite positive conservative upper; it can be taken nondecreasing by choosing the largest certified R(d) nonincreasing d. For a generic scalar profile χ(d) on transition [d0,d1], use d derivative (not normalized s). Direct outer+diagonal cost
C_d,out,local ≤ 2 (|A|+6BH)√(8LH) sup_d [4χ(d)^2|χ′(d)| G(d)].
(The old formula had α_max/Δ ×√Cγ,2.) This avoids multiplying unrelated maximizers of derivative and close radius; the other-mask cube remains ≤1. No joint max replaced by unproved cancellation.

There is exact optimal weighted derivative profile for this envelope. Given positive bounded measurable G with ∫1/G positive finite, let I=∫_{d0}^{d1} G(s)^−1 ds, and on transition χ(d)^3=1−I^-1 ∫_{d0}^d G(s)^−1 ds. Then χ from1→0, and 4χ²|χ′|G=4/(3I) almost everywhere by differentiating χ³. Any absolutely continuous profile satisfying endpoints has sup weighted derivative≥4/(3I) by integrating (4/3)|dχ³|, so this choice exactly minimizes this *specific* weighted envelope. For rigorous smooth/weak field use G≥positive constant (regularize zero), χ³ Lipschitz, S=χ^4=(χ³)^(4/3) with bounded weak derivative and zero derivative at upper endpoint. W=χ² need not be differentiated in polynomial-field divergence, only algebraic GN support; other products remain Lipschitz for S. At lower endpoint weak derivative may jump (S continuous); smooth derivative vanishing can be ensured by replacing 1/G by smooth nonnegative density ζ/G with ζ≤1 and compact interior support, normalized, and use G a smooth overestimate of actual step certificate where needed. Then weighted sup≤4/(3∫ζ/G), approaches optimum by approximation, genuine finite local-error proof requires actual source upper envelopes. This changes shape according to true radial support, unlike uniform shape veto or mere linear slope retune. The same profile can trade off inner pair envelope with weight b_max(R)G using a combined positive weighting, but exact full total coefficient still separate; no claim finite gate pass. Source-defined actual gamma upper bounds currently qualitative, so a target-free explicit upper of Cγ,2 as a function of R is next necessary work.

## 3. Optional combined raw-J lower component (not a veto alone)
Actual source Fourier-positive f_t contacts ideal first shell f_t(a)=e^-t. Since f_t and f_t′ vanish at infinity, f_t(a)=∫_a∞(r−a)f_t″(r)dr; thus sup_{r≥r*}r³||D² f_t||≥2a e^-t (∫_a∞(r−a)r^-3=1/(2a), a≥r*). Q_F≥H a e^-t. Exact ideal density-one lattice Gaussian Poisson gives 1+m_t≥π a²/t (zero dual mode, others nonnegative). Hence B_raw=∫c√t√((1+m_t)Q_F)≥ c√(π a³H)∫e^-t/2=4√H/a^(3/2). This is lower bound on displayed smooth missing-mask envelope, not actual weighted derivative. If choosing global discarded tag bound K_clip≥2K0/d0 (as current sum of trace/premium lost-tag coefficients), this contributes missing raw-J penalty ≥4B√L √K_clip·4√H/a^(3/2), so tiny d0 carries a significant independent cost. A new weighted missing-mask bound could remove dependence on this chosen K_clip; not claimed universally mandatory. Baseline u and separate premiums still unresolved even if this and local derivative profiles improve. No new physical endpoint or target.
