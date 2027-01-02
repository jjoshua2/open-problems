# Wigner new local LP direct-inner derivative generic materiality obstruction (exact), 2027-01-02

Source-only generic parameters, no target. Both local mask Fourier and weighted raw-J published72db7d339509f8c31861abe49ab01d618ee2a980. The full displayed coefficient C_eff = baseline loss u + premium derivative loss + C_d,outer + C_d,inner + C_r,outer + C_r,inner + C_J,new (or min earlier raw-J envelope); all terms nonnegative. The last independently checked notes SHA269c7f04… and ceacec99… give explicit expressions. Necessary finite materiality gate C_eff/t<100/7 and t>t_min>12/5 for source catalogue global diagnostic only, not new target data. Here delete every term except newly displayed local d-mask inner derivative, never reusing old inverse-sixth main force veto.

Prior independently reviewed generic rectangle domain H∈[7.8,16], λ∈[0,.1], λ>0 actual, g=ψ_ε(H+S_per)−T_w>0 with S_per<1, m=min(H,T)<9, L=2H+η_p≥2H, t≤A m, A≤3/(2√L), B/A≥1/(6L). Source h_t(r*)≥¾e^(-s0 t) for t≥8, s0=H^-2/3/a²<1/4, and h_t(a)=0. Integrating √h derivative as already proved gives sup_{r≥r*}r³γ_t≥729 h_t(r*)/(64 a² H). Positive real a²=2/√3, 23/20<a²<7/6, a>21/20, a³<4/3, 7/4<√π<9/5 and e<11/4.

For f_w=c√t e^-λt, c=2/(a³√π)>5/6, Cγ,w=∫f_w sup r³γ and K0=sup f_w/μ=2/(a²eλ)>48/(77λ). Let k=s0+λ. Since √t≥14/5 for t≥8,
Cγ,w > (5/6)(3/4)(729/64)(6/7)/H·(14/5)e^-8k/k.
Displayed new local term C_d,inner=(60B/Δ_d)H^(3/2)√(2L Cγ,w K0). By Δ_d=d1−d0≤g (sum d1+r1≤g and positive r1/d0), B/A≥1/(6L), t≤A m, and √L<3m/(2 t_min), 
C_d,inner/t > 16 H^(3/2)/m²/g √(2 Cγ,w K0).
This is lower bound on displayed sufficient coefficient, not on true signed derivative or every alternative bound. All other losses free.

Exact rational rectangle verifier (generic constants only):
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
  k=shi+l1
  assert 0<k<8
  exp=(1-k/F(8))**64
  C=F(5,6)*F(3,4)*F(729,64)*F(6,7)/H1*F(14,5)*exp/k
  K=F(48,77)/l1
  R=512*H0**3/mhi**4*C*K/(g*g)
  if worst is None or R<worst:worst,wp=R,(i,j,g,k)
  if R<=F(100,7)**2:bad+=1
assert (cnt,zero,bad)==(4100,1860,0)
assert worst>F(100,7)**2
print(cnt,zero,cnt-zero,bad,wp[:2],worst.numerator//worst.denominator)
print('g',wp[2],'k',wp[3])
```
Observed 4100 rectangles, 1860 nonpositive-gap, 2240 remaining, zero violations, floor min squared ratio591, worst(159,13), g upper2235699533/500000000, k upper3807/23000. Compare10000/49<205. Valid outward directions as prior: upper g from H_hi+1, λ_lo in ψ and λ_hi in T_w lower; s0 upper from H_lo; H³ lower H_lo³, m^4 upper min(H_hi,9)^4, λ≤λ_hi, H≤H_hi. exp lower (1−k/8)^64 ≤ e^-8k by 1−x≤e^-x, k<8. No actual minorant evaluation, no catalogue row.

Distinct immediate improvement and its separate generic veto: use unfiltered local ℓ_j^d=∫μ D_j rather than d_j=∫f_w D_j in direct pair Cauchy. Same offdiagonal bound with Cγ,2=∫f_w²/μ sup r³γ replacing Cγ,w and local ℓ replacing d_j. Because sum ℓ_j^d=2ND_d, no K0 (exact source). New term (60B/Δ_d)H^(3/2)√(2L Cγ,2). Now f_w²/μ=c² a√π t^(3/2)e^-2λt, k=s0+2λ; t^(3/2)≥(14/5)t gives exact Cγ,2 lower via ∫_8∞ t e^-kt = e^-8k(8/k+1/k²). Same necessary squared ratio without K0. Exact verifier as above with four narrow line changes:
```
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
  R=512*H0**3/mhi**4*C*K/(g*g)
  if worst is None or R<worst:worst,wp=R,(i,j,g,k)
  if R<=F(100,7)**2:bad+=1
assert (cnt,zero,bad)==(4100,1860,0)
assert worst>F(100,7)**2
print(cnt,zero,cnt-zero,bad,wp[:2],worst.numerator//worst.denominator)
print('g',wp[2],'k',wp[3])
```
Observed same4100/1860/2240/0, floor min squared ratio261, worst159,0, g upper4084328497/500000000, k upper651/4600. Even fused-scale direct cost fails this *displayed* envelope. No statement actual term cannot cancel.

Next distinct proof candidate: actual positive d_j mask says every individual lift weighted gap integral ≤d1. Thus if a certified source lower bound inf_{r≤R}∫f_w h_t(r)dt>d1, all incident lifts r>R (can use previous high-scale lower for R≤a/2, or actual sharper pinned f bounds). A family of fixed relative lift points separated by shortest period d has at most one in radius d/2; the others have sum r^-3≤3∫_{d/2}∞(2u/d+1)^2 u^-4 du=56/d³. Hence for every offdiag i,j incident on capped j, b_ij≤R^-3+56/d³, and of course b≤H. In the pair Cauchy proof replace H² from b²≤H² by min(H,R^-3+56/d³)^2, leaving Σγ≤H sup_{r≥max(r*,R)}r³γ. This produces C_d,inner=(60B/Δ_d)b_max√(2 L H Cγ,2(R)) instead of H^(3/2), with genuine pair-support information and no minimum-image deletion. Need new exact parameter screen including d1 versus Δ_d tradeoff, preferably tighter all-scale local gap lower as high-scale crude likely too weak. Another distinct field choice p_θ(x)=(1+θ−θ x/L)/√L, 0≤θ≤1/2, has xp_θ²≤1 (derivative ≥0 on [0,L]) and lowers B=θ/(2L^(3/2)); may trade actual trace and anisotropy baseline against derivative penalty. Constant θ=0 fails zero-loss t≤min(H,T)/√(2H)≤√(T/2)<12/5, so nonzero curvature essential. Need independently derive new actual baseline and optimize slope/shape under strict gate, not simply claim reduction. No target or implementation.

Separate missing global premiums and harmonic baseline cannot rescue either veto since their costs are nonnegative and were set to zero. This is a structural nonwin of the two conservative direct-mask derivative envelopes, not a no-go for Wigner crystallization or for sign-sensitive estimates. Independent review requested.
