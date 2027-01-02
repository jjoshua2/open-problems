# Wigner weighted split: rigorous generic nonwin of the signed unweighted-main bound, and distinct local LP-gap mask recovery

Source-only finite-materiality screen after independent weighted same-lift split PASS, published 93e78634d236415384e36381ecc7907d7f8f533e. Exact prior source CONCAVE-GAUSSIAN-TRACE-FILTER.md Git7e5106c392c3dcb8316ac5782aeaea3206007fa3, FILTERED-TRACE-ABSOLUTE-INNER-OBSTRUCTION.md Git a85bb8966d79e6d6e58dc79e09ef0645f31b8310 (fcd2c7b9), reviewed weighted split note SHA267d70c8c02151bd2d2b4015cb86a52a99ba4ddce8f5d3c91367709418cf4c43 and independent SHA105bb35032dba1530ac0374a2485963f7dc4dc185946ee02501bd0959bf5eb7d. Actual primary large-t bound source PRIMARY-DEEP-CORE-METRIC-SPLITTING.md at 93e78634... §1 equation (A), and ideal T lower HARMONIC-TWO-MOMENT-SAFETY-FLOOR.md same commit (T>8858/1000). Primary OpenAI theorem remains conditional pinned a2bbc6fd79ca59f967fa6599169d1e688ca75185. No target energy, catalogue calculation, fit or publication. This is a new obstruction for the displayed conservative **signed unweighted main term**, even eliminating weighted missing-mask Mε/Bε, cross-lifts, raw-J derivative and every other penalty. It does not exclude the true signed term, a different field or physical Hamiltonian.

## 1. Required cap and filter parameter domain

Prior necessary gate t(t−C_eff δ*)>8ell δ*², δ*>.07 gives C_eff/t<100/7 and t>t_min=√(8π^(3/2))c*, existing source global c*≥35997/100000 for all73 finite rows. No new individual scores. Elementary π>157/50 and exact rational 64(157/50)^3(35997/100000)^4>(12/5)^4 give t_min>12/5. Use inherited baseline t≤A m, m=min(H,T), T<9, A=(3L−η_p)/(2L^(3/2))≤3/(2√L), L=2H+η_p≥2H. Then H<729/[8(12/5)^2]<16. This bound is conditional on the existing sufficient formula's t baseline, not a universal physical Hessian cap.

Use exponential trace filter λ=ε²/a²>0, Y*=H+S_per, ψε(Y*)=(Y*^(-2/3)+a²λ)^(-3/2). In original d>3a scope, S_per≤19/d³<1, so Y*<H+1≤17. For every ideal lattice edge r≥a, its filtered inverse cube is r^-3(1+ε²/r²)^(-3/2)≥r^-3(1+λ)^(-3/2). Hence T_w≥T(1+λ)^(-3/2)>T0(1+λ)^(-3/2), T0=4429/500. Positive gap g=ψε(Y*)−T_w>0 implies Y*>T (alternatively concavity and g positivity imply H>7.858 using the displayed ideal bound), since ψε(Y*)/Y*≤(1+λ)^(-3/2) if a²Y*^(2/3)≥1. More generally direct comparison: ψε(Y*)>T0(1+λ)^(-3/2) forces Y*^(-2/3)+a²λ <T0^(-2/3)(1+λ), hence Y*>T0 because a²>T0^(-2/3); no reliance on stronger claim Y*>T if using T0. Thus H>7.858>7.8. Also
λ < [T0^(-2/3)−Y*^(-2/3)]/[a²−T0^(-2/3)] < [(6/25)−(3/20)]/[(23/20)−(6/25)] = 9/91 <1/10,
using exact rational power inequalities T0²(6/25)^3>1, 17²(3/20)^3<1 and (23/20)^2<4/3=a⁴. The generic rectangle [7.8,16]×[0,.1] therefore contains every feasible H, λ in this proof. λ=0 boundary harmless inclusion (not a selected filter).

## 2. Lower bound the displayed C_U at every generic feasible cap/filter

Set r0=H^(-1/3), s0=r0²/a²<1/4, because H>39/5, a²>23/20 and (39/5)^2>(80/23)^3. r0<a and actual first shell h_t(a)=0. Primary deep-core source Eq (A) is valid for every t≥4 and s∈[0,1] (not limited to the chosen deep-core radius): f_t(a√s) ≤e^-u(1+(7/3)u), u=t−π(17/50). For t≥8 and s0<1/4,
f_t(r0)/g_t(r0) ≤ e^(π17/50)(1+7t/3)e^[-(1−s0)t] <4(1+7t/3)e^-3t/4.
The last function decreases for t≥8 since logarithmic derivative ≤1/t−3/4<0. At t=8 it is 4(59/3)e^-6<1/4, using e>8/3, and e^(π17/50)<4 follows π<22/7, π17/50<11/10, e<11/4 and e^(1/10)≤10/9. Hence h_t(r0)≥(3/4)e^-s0t on the full ray, conditional only on actual pinned primary additive f upper.

Since nonnegative h_t has contact h_t(a)=0, apply fundamental theorem on the interval from r0 to its first radial zero, h_t>0 in the interior. |(√h_t)'|=√γ_t; extend to the zero by continuity/contact-safe bounds, or monotone interval exhaustion. Then √h_t(r0)≤√(sup_{r≥r0}r³γ_t)∫_{r0}^a r^-3/2 dr =2(H^(1/6)−a^-1/2)√sup. Therefore the actual displayed direct row envelope Q_D(t)=2H sup r³γ_t obeys
Q_D(t) ≥ [H/(2(H^(1/6)−a^-1/2)^2)] h_t(r0).
Minimizing x^6/[2(x−b)^2] over x>b, b=a^-1/2 gives x=3b/2 and minimum729/(32a²). This is a **lower bound on the chosen sufficient Q_D envelope**, not a lower bound on every possible GN operator bound or the actual force cost.

From previous exact positive Uε Gaussian mixture vε(t)=t²/(2a^6) times the expectation of exp(−λt V), V beta(5/2,3/2) (from density ∝v^(3/2)(1−v)^(1/2)); E V=5/8. Convex Jensen gives vε≥t²/(2a^6) exp(−5λt/8). The source displayed C_U=16a√π∫vε²√t Q_H(t)dt, Q_H=Q_D+Q_F≥Q_D. Combining, retaining only t≥8,
C_U ≥ [2187√π/(32 a^13)] ∫_8^∞ t^(9/2) exp[−κt]dt, κ=s0+5λ/4.
Using √t≥√8>14/5, √π>7/4, a^13<(64/27)(11/10), the prefactor for t^4 strictly exceeds128 by an exact rational computation. Thus
C_U > 128 I4(κ), I4(k)=∫_8^∞ t^4 e^(-kt)dt
=e^(-8k)[8^4/k+4·8³/k²+12·8²/k³+24·8/k⁴+24/k⁵].
No numerical integral of actual minorant, target evaluation or fitting. This lower bound is deliberately optimistic for the stated sufficient coefficient.

The published signed unweighted main displayed cost is C_main=(15B/(2Δ))√(L C_U), Δ=(1−θ)g≤g, B/A=1/[4(L+H)]≥1/(6L). Combined with t≤A m, √L<3m/(2t_min), gives
C_main/t ≥ (5 t_min/(6m²))√C_U/g > (2/81)√C_U/g.
We have discarded every other nonnegative contribution, including new Mε/Bε, and even enlarged parameter domain. If this lower bound alone exceeds100/7 the entire new displayed split cannot pass.

## 3. Exact rational rectangle verifier (generic constants only)

Fixed grid H intervals [i/10,(i+1)/10], i=78..159 and λ intervals [j/500,(j+1)/500], j=0..49, 4100 covering rectangle cells. Implement exact Fraction and integer root enclosure at scale 10^6. For each grid cell, monotonicity s0=H^-2/3/a²≤(20/23)H_low^-2/3, λ≤λ_hi gives an upper κ. Monotonicity ψε increasing Y and decreasing λ, T_w≥T0(1+λ)^(-3/2), yields upper g ≤[(H_hi+1)^(-2/3)+(23/20)λ_lo]^(-3/2)−T0(1+λ_hi)^(-3/2); outward root intervals in correct direction. If g_upper≤0 no actual gap possible. Otherwise I4(κ_hi) lower using e^-x≥(1−x/64)^64 for 0≤x<64 (1−x/64≤e^-x/64 and nonnegative). All terms positive and exact. Test squared lower ratio (2/81)^2*128 I4_lower/g_upper²>(100/7)^2 via rational comparison. This is bounded number of generic proof parameter cells, not catalogue targets, not using actual target energies.

Exact verifier run (stdlib only, no solver/primary source import or target data):
```python
from fractions import Fraction as F
from math import isqrt
S=10**6
def cbrt_int(n):
    lo=0; hi=1<<((n.bit_length()+2)//3)
    while lo<hi:
        m=(lo+hi+1)//2
        if m**3<=n:lo=m
        else:hi=m-1
    return lo
def root_bounds(q,d):
    n=q.numerator*S**d//q.denominator
    v=isqrt(n) if d==2 else cbrt_int(n)
    return F(v,S),F(v+1,S)
def inv23(q):return root_bounds(q**-2,3)
def inv32(q):return root_bounds(q**-3,2)
def I4lo(k):
    x=8*k
    assert 0<x<64
    e=(1-x/F(64))**64
    return e*(F(8**4)/k+F(4*8**3)/k**2+F(12*8**2)/k**3+F(24*8)/k**4+F(24)/k**5)
T=F(4429,500)
cnt=zero=bad=0; worst=None; wp=None
for i in range(78,160):
    H0=F(i,10);H1=F(i+1,10)
    shi=inv23(H0)[1]*F(20,23)
    ylo=inv23(H1+1)[0]
    for j in range(50):
        l0=F(j,500);l1=F(j+1,500)
        g=inv32(ylo+F(23,20)*l0)[1]-T*inv32(1+l1)[0]
        cnt+=1
        if g<=0:zero+=1;continue
        k=shi+F(5,4)*l1
        C=128*I4lo(k)
        R=F(2,81)**2*C/(g*g)
        if worst is None or R<worst:worst,wp=R,(i,j,g,k)
        if R<=F(100,7)**2:bad+=1
assert (cnt,zero,bad)==(4100,1860,0)
assert worst>F(100,7)**2
assert wp[:2]==(159,1)
print(cnt,zero,cnt-zero,bad,wp[:2],worst.numerator//worst.denominator)
```
Observed exact generic arithmetic: 4100 rectangles, 1860 nonpositive-gap excluded, 2240 remaining, zero violating cells, worst indices (159,1), floor of minimum squared lower ratio512 (vs required squared ratio 10000/49). Worst g_upper=3907254559/500000000, κ_hi=1639/11500. The square root separation is ample; independent reviewer should rerun generic exact code if desired. Additional rational checks all passed: t_min fourth-power bound, cube-root λ domain, a bounds, h_t/g_t 3/4 threshold, prefactor>128, s0<1/4, H<16. This veto is for new displayed signed main cost, even if Mε/Bε/cross-image/raw J/premium/baseline defect losses are all magically zero. The earlier full absolute coefficient veto remains. These finite formulae nonwin for every feasible parameter, but actual signed term could be favorable.

## 4. Distinct recovery: mask the local positive primary pieces rather than inverse-cube trace directly

The nonwin is driven by the positive high-scale vε(t)²~t⁴ envelope of the independently upper-bounded unweighted main force product; avoid paying this term at all, not a lower numerical integration tolerance. A new prospective mask architecture, source-only, follows exact local decomposition from primary Poisson normalization.

At each scale y_i−m= Σ_{offorigin lifts} h_t(r) + R_i(t), R_i(t)=(1/N)Σ_{k≠0}hat f_t(k) Re[e^(iξ_k x_i) overlineρ_k]. Indeed periodized g=f+h; f zero mode equals hat f(0)=f(0)+m, origin h(0)=1−f(0); exact cancellation yields the displayed equation. Include own nonzero lifts in local h sum, derivative zero; zero mode excluded. With trace filter weight f_w=c√t e^-λt define local d_i=∫ f_w Σ_offorigin h_t≥0 and r_i=∫ f_w R_i(t), signed. Then Y_w,i−T_w=d_i+r_i exactly. Replace single trace cutoff by product of separate smooth decreasing factors in d_i and r_i, zero at d_1,r_1>0 with d_1+r_1≤g. Nonzero product implies Y_w<T_w+g=ψε(Y*) and raw A_i<H by prior concavity; thus preserves actual Hessian cap without differentiating inverse-cube trace. Product flat if both d_i≤d_0, r_i≤r_0 with positive d_0<d_1 and r_0<r_1. Distinct from prior premium mask: this is a cap for actual trace, not just controlling GN residual.

Set K0=sup f_w/μ=c a√π sup t w(t). Sum d_i/N≤2K0 D_d because ordered h sum=2E_d. For subset B fraction p, Fourier row integrated sum N^-1 Σ_B r_i is bounded by 2/N∫f_w√(E_F E_{B,F}) using actual source inverse Fourier and c_t=hat f/(2N). By already reviewed weighted split E_{B,F}≤N(1+m)p+(7/2)E_t and Cauchy against μ,
N^-1 Σ_B r_i ≤ β_w√(p D_F)+2√(7/2)K0 D,
where β_w²=2C∫f_w²(1+m)√t, C=2a√π (the factor 2 outside cancels 4 against β²). Hence fraction r_i≥r_0 ≤ K(2√(7/2)K0,β_w,r_0)D; direct fraction d_i≥d_0 ≤2K0 D_d/d_0. No close-tag count. This already supplies a candidate explicit smooth mask with cap and derivative architecture based on local LP quantities.

Direct inner derivative cost can then be bounded without inverse-sixth main mixture. For i≠j, ∇_i d_j=∫ f_w Σ_period ∇_i h_t(r) (actual safe directed derivative), ||J_ij||≤2b_ij, b_ij=Σ r^-3. Cauchy over all lifts/scales gives for capped j, arbitrary 0≤S_i≤1,
||Σ_{i≠j} S_i J_ij ∇_i d_j||≤4√(d_j)√(∫ f_w Σ_{i,λ}b_ij² γ_t)
≤4 H^(3/2)√(C_γ,w d_j),
C_γ,w=∫ f_w sup_{r≥H^-1/3} r³γ_t(r)dt finite from actual source. Uses b_ij≤H and Σ_lifts γ_t≤H sup; all periodic cross-lift terms included. If direct mask transition width Δ_d=d_1−d_0, actual S derivative factor ≤15 C_j/(2Δ_d) times ∇d_j; combine ||Cg||≤2√(LND), Σ d_j≤2K0 ND_d to give direct inner term per-particle ≤(60 B/Δ_d) H^(3/2)√(2 L C_γ,w K0) D. No actual same-lift unweighted Uε main cost, no transition count in this direct term, and f_w rather than vε high-power Gaussian weight. Direct diagonal derivative ∇_j d_j also has weighted local-gap bound 2√(d_j H C_γ,w), supporting outer derivative replacement. The Fourier row mask derivatives and their signed/periodic product with J remain to be derived and audited; no claim on full new coefficient or recovery. This is a genuine next proof question rather than retuning the two vetoed absolute/signed-main sufficient formulas. Independent review and further targeted analytic work needed. No new endpoint, physical phase or target arithmetic.
