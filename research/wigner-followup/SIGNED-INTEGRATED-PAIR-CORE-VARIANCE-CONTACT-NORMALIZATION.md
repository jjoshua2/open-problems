# Wigner signed integrated pair moment: quantified core variance and contact-normalized source route
2027-01-02. Distinct continuation of independent signed pair moment note SHA4535d4ee6165f174f18ef8b8208ad56056d0213b58c9257d45f262ddc214f6e2 (actual source curvature pinned and restricted old fixed-roster veto valid). No catalogue/target arithmetic, no evaluation of actual interpolation coefficients. This gives a rigorously positive but too small uniform core variance subtraction, and a contact-normalized exact identity for a genuinely sharper signed source quadrature. Does not establish a competitive global envelope.

## 1. Exact old/new moment at fixed radius
Write s=r²/a², a²=2/√3, μ(dt)=dt/(a√π√t), f_w=c√t exp(−λt), c=2/(a³√π). Actual h_t=g_t−f_t≥0; P_w(r)=∫f_w h_t dt; L_pair(r)=∫μ h_t dt. Derivatives are in physical radius. For L_pair>0, normalized measure ν=μ h_t dt/L_pair and z_t=f_w h_t'(r)/(2 μ h_t) on h_t>0. Then Γ_pair=P_w'^2/(4L_pair)=L_pair(Eν z)^2 and old per-radius moment ∫(f_w²/μ)γ_t ≥L_pair Eν z², equality except possible nonnegative contact-γ slack. Difference≥L_pair Varν(z). For disjoint scale windows A,B of positive ν masses p_A,p_B, if their z values separated by Δ, Varν(z)≥p_A p_B Δ² by two-window restriction of (1/2)E[(z−z')²]. In unnormalized masses M_A=∫_A μh,M_B=∫_B μh,
old moment−Γ_pair≥M_A M_B Δ²/L_pair.
This retains signed t cancellation before squaring. Actual periodic diagonal/offdiagonal use sup r³Γ_pair, not old sup-then-integrate. No claim larger radii share any bound below.

## 2. Uniform actual source control on a fixed generic core interval
Fix λ=1/100 and generic radius r∈[2/5,31/50], the core segment containing the earlier H14 cap floor and roster endpoints; no target geometry. Then s≤(20/23)(31/50)^2<17/50 by a²>23/20. The actual positive Fourier minorant is positive definite (nonnegative Fourier transform), so |f_t(r)|≤f_t(0) and 0≤f_t(0)≤1. For t≥4 actual primary additive f_t(0) upper exp(−(t−κ))[1+7(t−κ)/3], κ=17π/50∈(1,1.1). Therefore for t≥24,
|f_t(r)|/g_t(r)≤(1+7t/3)exp(1.1−(33/50)t)<1/1000,
using monotonic decrease of polynomial·exponential over t≥24 and exact positive finite Taylor lower for exp at endpoint. Independently reviewed actual source global normalized first s-jet |f_{t,s}'|≤50000 u exp(−u−κs), u=t−κ. Hence
|f_{t,s}'|/(t g_t)≤50000 exp[−(33/50)(t−1.1)]<1/50
for t≥24, exact finite positive exponential lower. Thus h_t≥(999/1000)g_t, h'_s<0, and 0.97≤|h'_s|/(t h_t)≤1.03 since (.98)/(1.001)>.97 and (1.02)/(.999)<1.03. No numerical interpolation, only pinned source bounds. In physical radial z_t this gives exact range
z_t=−(3r/2) t² exp(−t/100) θ_t, .97≤θ_t≤1.03,
using f_w/μ=(2/a²)t exp(−λt), radial derivative 2r/a², a^4=4/3. Fixed windows A=[24,25], B=[36,37]. t²exp(−t/100) increasing below200; exp(−1/4)≤4/5 and exp(−.36)≥16/25. Therefore every B score strictly more negative than every A score, separation at least
Δ0=(3/5)[(97/100)36²(16/25)−(103/100)25²(4/5)] >173.734
(use r≥2/5). All bounds uniform in fixed r interval, no target.

## 3. Quantified absolute variance subtraction, too small for present goal
Actual L_pair=1/r−∫μ f_t. Fourier positivity |f_t(r)|≤f_t(0) as above. Split t<4 with f0≤1, t≥4 with f0≤4e^-t(1+7t/3), μ≤(80/147)t^-1/2 by a>21/20,sqrtπ>7/4. Thus uniformly r≥.4,
L_pair≤5/2+320/147+(160/147)(3/8)^4(38/3)<5,
using e>8/3. This is a much sharper simple uniform raw pair value than the crude normalized jet bounds, but alone not derivative smallness.
For width-one windows, a<13/12,sqrtπ<9/5 imply 1/(a√π)>20/39; √25=5, √37<7. With e^-x≥(1−x/128)^128, both x positive <128, obtain
M_A≥(999/1000)(20/39)(1/5)(1−(17/50)25/128)^128,
M_B≥(999/1000)(20/39)(1/7)(1−(17/50)37/128)^128.
Therefore for every generic r∈[.4,.62],
r³ [∫(f_w²/μ)γ_t dt−Γ_pair(r)]≥(.4)^3 M_A M_B Δ0²/5≥7.78×10^-10.
Exact generic rational audit signed-variance-generic-rational-audit.py SHA5fc24ccdc316734ffc9057cd9d1b98447add549a0b8f2b63fb824874b62394a1, bounded CPU5 AS128MiB CPU10 timeout20, native0:
Lmax ceiling milli 4950
separation floor milli 173734
window1 lower floor 1e-12 15515887
window2 lower floor 1e-12 129877
r3 moment variance subtraction floor 1e-12 778
Original exact generic audit v1 SHA7f125438ffefdd878b6ead96867461d841f4a5a80b97db1c9972b401e6a9e24f stopped native1 at overoptimistic rr>1e−9 assertion; actual corrected v2 threshold weaker and retained exact floor. No hidden target or fitting. This proves quantitative strict improvement to the per-radius reweighted unsigned moment on this core band, but **not** to the supremum over all r≥R. Even on the band, guaranteed subtraction is negligible relative to old contact lower ~11.657 and enormous coarse upper. Thus this two-window lower using current coarse source jets is practically NONWIN for material coefficient, not physical no-go or proof signed moment cannot win. Prior fixed roster veto still exactly valid for its old moment only.

## 4. Genuine contact-normalized alternate source integral, next path
At first-shell contact r=a, every actual primary h_t(a)=h_t'(a)=0 (nonnegative smooth at interior zero), so P_w(a)=P_w'(a)=L_pair(a)=L_pair'(a)=0. The source derivative envelopes justify differentiation under both integrals in a neighborhood bounded away from zero (large t exponential, small reciprocal tail). L_pair''(a)>0 rigorously: every t contact curvature is nonnegative. For t≥τ, at s=1 actual improved normalized side jet |f_{t,ss}''(1)|≤9700 u e^-t; Gaussian second s derivative=t² e^-t. For t>9700, t²>9700 u thus h_{t,ss}''(1)>0, and h_{t,rr}''(a)=4/a² h_{t,ss}''(1) positive since h_s'=0. Integrating a positive interval of that tail gives strict L_pair''(a), though only an absurdly weak quantitative lower via this coarse estimate.
Exact Taylor integrals, for any h≠0 with r=a+h>0:
P_w'(a+h)=h∫_0^1 P_w''(a+uh)du,
L_pair(a+h)=h²∫_0^1(1-u)L_pair''(a+uh)du.
Hence
Γ_pair(a+h)=[∫_0^1 P_w''(a+uh)du]^2/[4∫_0^1(1-u)L_pair''(a+uh)du]
whenever denominator positive. This formula cancels contact zero exactly, extends continuously to a with value P_w''(a)^2/[2L_pair''(a)] for limiting envelope. Thus an actual **signed integrated second jet** source enclosure near shell avoids the h≈0 division and the old per-scale unsigned Glaeser sup. It is not merely another cutoff or radius retune. To quantify, implement pinned source interval evaluation of actualJ coefficients via explicit finite approximation/Schur–Neumann map and its exact source norm remainder, signed integration over t including reciprocal small tail and actual large Gaussian/f correction. Apply directly to P_w'' and L_pair'' on fixed generic radial intervals around a, evaluate normal Taylor quotient where denominator strictly positive; use direct signed P_w' and L_pair away from contacts, old proven tail envelope at large radius. Need actual quantitative lower L_pair'' at contact from much earlier meaningful t range, not just >9700 proof, and source interval error sizes. No claim of universal contact curvature for other nodes without checking their exact identities. This is a concrete new rigorous reduction of a zero-denominator source obstacle, but actual coefficient implementation and upper proof remain open. No numerical target/physical endpoint.

Verdict: useful structural lemma + weak quantified variance; current coarse two-window method not sufficient, no full materiality. Independent review requested.
