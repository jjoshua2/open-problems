# Wigner local positive-gap joint transition/periodic pair-lift envelope, 2027-01-02

Source-only conditional new bound, no target/candidate/catalogue arithmetic. Distinct from signed triangle work and old inverse-sixth or flattened linear parameter retunes. Uses actual local LP mask definitions and explicit primary deep-core f_t upper (valid t≥4 and s=r²/a²∈[0,1]), exact reviewed source rectangle note6c5649d8f5e0437a84a5b4039c7bae567671ad7356119381eab8440c19edc258, and new exact quintic improvement106cc98601f47dce5fa225220776f7cf3cfbca4a7c44b13b27b6c820fc023259.

## 1. Actual local gap implies a stronger *per-lift* radius on transition tags
For nonnegative h_t=g_t−f_t, d_j=∫ f_w Σ_offorigin h_t (including constant own images), f_w=c√t exp(−λt), c=2/(a³√π). At d-mask transition s=(d_j−d0)/Δ∈(0,1), every individual other-label lift contributes nonnegative ∫ f_w h_t and hence ≤d_j=d0+Δs. For R≤a, t≥4, the source bound f_t(a√s')≤exp(−u)(1+7u/3) with u=t−κ, κ=π17/50, holds uniformly all 0≤s'≤1. If actual lift radius r≤R, 
h_t(r)≥max(0, exp(−tR²/a²)−exp(−u)(1+7u/3)).
Define `Gap(R,λ)= c∫_4∞√t exp(−λt) max(0, exp(−tR²/a²)−exp(−(t−κ))(1+7(t−κ)/3))dt`.
If certified lower Gap>d0+Δ s_+ for any transition cell s≤s_+, every lift incident on j has r>R. This explicitly uses actual local nonnegative defect, not a guessed nearest neighbor, not all labels (only active d transition tags). Also cap support separately gives r≥r*=H^-1/3 for all actual incident lifts. 

## 2. Periodic pair-lift mass with nearest lift and exact ± lattice pairing
Let d the shortest nonzero lattice period, r the minimum radius of other-label pair lifts, attained at x with |x|=r, so complete b_ij=Σ_λ |x+λ|^-3. If r≥d/3, all lifts separated by≥d, disk packing radius d/2 gives count n(u)≤(2u/d+1)^2. Integrate actual count layer cake:
b=3∫_{r}∞ n(u)u^-4 du ≤12/(d²r)+6/(dr²)+1/r³≤117/d³.
If R≤r≤d/3, distinguish nearest λ=0 and pair every ±λ≠0. For T=|λ|, u=r/T<1, pair sum maximal when x parallel to λ: as function cosθ, sum of two (T²+r²±2Tr cosθ)^-3/2 is even convex, max endpoints. Thus paired relative factor ≤F(r/T)=[(1−r/T)^-3+(1+r/T)^-3]/2=(1+3(r/T)^2)/(1−(r/T)^2)^3, nondecreasing in r/T. T≥d and Σ_λ≠0|λ|^-3=S_per≤19/d³, so
b≤r^-3+(19/d³)F(r/d).
The RHS convex in r on (0,d), because it is sum of convex r^-3 and (1±r/d)^-3. On [R,d/3], max at either endpoint; endpoint d/3 coefficient 27+19F(1/3)=27+19·243/128<117. Thus for R<d/3,
`b≤b_max(R)=min(H,max(R^-3+(19/d³)F(R/d),117/d³))`.
If R≥d/3 use just min(H,117/d³); without any certified R use H. Every term actual periodic, no minimum-image substitution, no double-count self and no presumed offdiag cancellation. Replacing d by known smaller d_min>0 in displayed upper valid since F nondecreasing. 

## 3. Joint derivative multiplier, improvement within original field
Define α(s)=120χ(s)^2 s²(1−s)^2 =4χ²|χ'_s|. Actual |∂S_j/∂d_j|≤C_j α(s)/Δ (other mask product cube ≤1, no division at zeros). For each transition cell establish R(s) as above. Fused-scale direct pair bound (earlier exact):
∥Σ_{i≠j} S_i J_ij ∇_i d_j∥ ≤4 b_max(R) √(H Cγ,2(R) ℓ_j^d),
where ℓ_j^d=∫μ D_j, Cγ,2(R)=∫(f_w²/μ) sup_{u≥max(R,r*)}u³γ_t du. All b products use actual full periodic pair mass; proof is joint Cauchy over t and lifts against μ, ∥J_ij∥≤2b, then b²≤b_max² and Σγ≤H sup. This is valid on each transition cell. Cγ,2(R)≤Cγ,2(r*) if use common conservative source moment.
Combine with ∥Cg∥≤2√(LND), Σℓ_j^d≤2ND_d and Euclidean Cauchy:
`C_d,inner,new ≤ (8B/Δ)√(2LH) sup_{s∈[0,1]} [α(s)b_max(R(s))√Cγ,2(R(s))]`.
The displayed earlier fused coefficient60B H^(3/2)√(2L Cγ,2)/Δ is recovered when sup replaced by (15/2)H √Cγ,2. Same derivation unfused with ℓ→d and Cγ,2→Cγ,w K0. No population-factor assumption. Global mask-loss counting and premium/trace baseline independent. 

## 4. Exact generic feasible cap example, local multiplier improvement ≳4.57×
Fix source-only H=14, λ=1/100, d0=1/10, Δ=3, d1=31/10, r1=1/2, r0=1/4 (filter mask thresholds not target fitting). Existing d>3a and a>21/20 give d_min=63/20. This is a valid concavity cap-gap geometry: Y*=H+S≥H; T_w≤T<9. H^(-2/3)<173/1000, a²<7/6, set x=173/1000+(7/6)λ, exact x³(63/5)^2<1 ⇒ ψ(Y*)>63/5 ⇒ g>18/5=d1+r1. This does not certify actual full baseline t or total C_eff gate.

Integrate analytic gap lower over t∈[4,64] width1/8 cells, using c>5/6, a²>23/20, κ<107/100 by π<22/7, actual exp lower/upper via alternating series at scaled x/64 degree7/8 and positive 64th power, rational outward decimal rounding 10^-12. For each t cell lower g_t at upper endpoint and upper f_t at lower endpoint (u→exp(-u)(1+7u/3) decreasing for u>4/7); weight lower c√t_low exp(-λt_hi). Discard t outside finite range and pointwise negative lower values. Fixed R roster .44,.46,...,.62; obtain rational Gap lower, assign strongest R whose gap strictly exceeds d0+Δ s_hi for each of 1000 transition cells. Bound χ at lower endpoint, s(1−s) at point nearest1/2. No target or solver. Exact code:
```python
from fractions import Fraction as F
from math import isqrt
S=10**12
def floor(x):return F(x.numerator*S//x.denominator,S)
def ceil(x):return -floor(-x)
def exp_pair(x):
 assert 0<=x<=64
 y=x/64;term=F(1);v=term
 for n in range(1,9):
  term*=-y/n;v+=term
  if n==7:lo=v
 hi=v
 assert 0<lo<=hi<=1
 return floor(lo**64),ceil(hi**64)
def sqlo(x):return F(isqrt(x.numerator*S*S//x.denominator),S)
def gap(R,lam):
 sum_=F(0)
 for i in range(4*8,64*8):
  u=F(i,8);v=F(i+1,8);z=u-F(107,100)
  g=exp_pair(v*R*R*F(20,23))[0]
  f=exp_pair(z)[1]*(1+F(7,3)*z)
  w=F(5,6)*sqlo(u)*exp_pair(lam*v)[0]
  sum_+=floor(w*max(F(0),g-f)/8)
 return sum_
H=F(14);lam=F(1,100);d0=F(1,10);Delta=F(3);dmin=F(63,20)
rs=[F(k,100) for k in range(44,64,2)]
G={r:gap(r,lam) for r in rs}
def chi(s):return 1-10*s**3+15*s**4-6*s**5
def bmax(r):
 u=r/dmin
 return min(H,max(r**-3+19/dmin**3*(1+3*u*u)/(1-u*u)**3,117/dmin**3))
M=F(0);im=None;mr=None
for i in range(1000):
 a=F(i,1000);b=F(i+1,1000);m=max(a,min(b,F(1,2)))
 usable=[r for r in rs if G[r]>d0+Delta*b]
 r=max(usable) if usable else None
 z=bmax(r) if r else H
 V=120*chi(a)**2*m**2*(1-m)**2*z
 if V>M:M,im,mr=V,i,r
assert M<30
print('gap floors per R',[(str(r),str(floor(G[r]*1000)/1000)) for r in rs])
print('joint maximum upper',ceil(M),im,mr,'old',F(15,2)*H,'half only',F(15,4)*H)
# g>3.6 from H≥14, Y≥H, T_w<T<9; upper H^-2/3 certified via rational bracket
# H^-2/3 < 173/1000 iff cube(173/1000)*H^2>1
assert F(173,1000)**3*H**2>1
x=F(173,1000)+F(7,6)*lam
assert x**3*F(63,5)**2<1 # psi >12.6, so g>3.6
print('generic cap/filter slack exact g>3.6')

```
Actual exact generic output: Gap lower R=.44 5.738311163057; .46 approximately4.68483; .48 3.805063746248; .50 3.069702941304; .52 2.458234881974; .54 1.950493870901; .56 1.531543026103; .58 1.186454076999; .60 .905102351357; .62 .67788424976. Exact joint alpha*b_max upper=114717454417/5000000000=22.9434908834, worst cell index362 with R=.56. Old coarse sup=(15/2)H=105, half bound alone=(15/4)H=52.5. New bound, even throwing away local reduction in Cγ,2(R), reduces coefficient by at least 105/22.9434908834>4.57; relative to half-only >2.28. All bounds unconditional uniform in actual distinct configurations on that declared support and shortest period premise. This is a concrete mathematical improvement to conservative coefficient, not numerical evaluation of actual Cγ,2 or full derivative sum. Remaining raw-J, global K_clip, GN premium losses, baseline, and actual upper moment bounds still need work; prior generic obstruction cannot automatically transfer to this new smaller displayed coefficient. No finite catalogue energy/state or phase claim.
