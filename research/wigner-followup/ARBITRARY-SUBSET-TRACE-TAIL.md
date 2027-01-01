# Wigner arbitrary-subset inverse-cube trace tails: quantitative linear defect lemma (independent)

Source-only mathematical result, no catalogue arithmetic or numerical target. Root diagnostic exact SHA256 e5baffde276e29f4a1148540e49e3faa7beb8c4db84cb561831d5b218b10abf8. Reauthenticated literal RIGIDITY.md Git blob 3d213c83ec7d72744a53bd8e9632aab6e00c03b5 at ba4097d528fdbd5b33915b72d8e44c676bd4b4eb (SHA256 1ba3fa90f6090583c1a0b080f729b465fd0ce96b45bb240a4d5aa68ecab2d9e7); FORCE.md Git e0ee9e7c9bf112f69eea49ca979ce12823d3b04c at b76b0f469516082ec24182ee15277fecd8eae90e (SHA256 e0da18402a30c3e803e45b8cacdaf8e4dc78410be5e658f4bd0d7fb1f392c782). Only cited sharp Gaussian comparison, RIGIDITY (1)–(3), and elementary packing/integration below needed. Conditional on that primary theorem, not local Lean verification.

## 1. Weighted subset lemma

Use density-one a=(4/3)^(1/4), s=r²/a², y_i(t), m(t), l(t)=L(t)/N≥0 and classical excess D, all exactly RIGIDITY (1)–(2). Then ∫ l(t)t^(-1/2)dt=C D, C=2a√π. For arbitrary label subset B, p=|B|/N and e_B(t)=N^(-1)Σ_{i∈B}(y_i(t)−m(t)), (3) gives

|e_B(t)|≤3 l(t)+√[2(1+m(t))p l(t)].

Indeed |e_B|≤l+√(l [2(1+m)p+3l])≤(1+√3)l+√[2(1+m)p l]≤3l+the square root. Thus for any nonnegative measurable f with the following bounds finite,

|∫ f e_B|≤α_f D+β_f√(pD),
α_f=3 C sup_{t>0}(√t f(t)),
β_f²=2 C ∫_0^∞ f(t)² (1+m(t))√t dt.

Use Cauchy–Schwarz with l(t)t^(-1/2) in the second term. The identity holds for the same B at every t even if B chosen from the full configuration and depending on all distances. If pη≤αD+β√(pD), η>0, then

p≤K(α,β,η)D, K=((β+√(β²+4ηα))/(2η))².

For D=0 the inequality directly forces p=0; for D>0 put x=√(p/D). No sign cancellation or population assumption.

For explicit integrability, in normalized triangular coordinates minimum distance1, disjoint radius1/2 disks show number of nonzero sites with squared radius≤u at most 4u+4√u, with the origin included in packing then removed. Hence m(t)≤4/t+2√π/√t by summing via t∫_0^∞e^(−tu)n(u)du. RIGIDITY §3 also gives m(t)≤7e^(−t) for t≥11 (its explicit 6+64e^(−2t) bound). Both are uniform. Put c=1/(a³Γ(3/2)), so T=c∫√t m(t)dt and Y_i=A_i+S=c∫√t y_i(t)dt, S own nonzero period images as in FORCE. All positive inverse-cube image sums converge at distinct positions, so Tonelli valid. No shortest-period assumption needed for this lemma (a uniform numerical S bound may require one separately).

## 2. Close-tag bound

Choose any fixed 0<σ<1; C_σ is the set of labels with any off-origin image at distance ≤σ a, including own translates. Choose an integer J≥11 such that g=e^(−(J+1)σ²)−7e^(−J)>0; e.g. any J>(log 7+σ²)/(1−σ²) in addition to ≥11. On [J,J+1] each close tag has y_i−m≥g. With f=indicator of this interval,

p_close≤K_c D, K_c=K(3C√(J+1), √[2C(1+7e^(−J))√(J+1)], g).

This bound does not assume that close tags are rare by packing; it proves rarity by comparison. It remains true if the cell has short periods and all tags close, in which case D cannot be small.

## 3. Near-T upper trace tail for all labels

Fix any slack η>0. For U≥22 choose U large enough that

E_tail = 2√2 c ∫_{U/2}^∞ √u e^(−σ²u)m(u)du ≤ η/2.

Explicit permitted sufficient bound: write x=U/2, k=1+σ², then E_tail≤14√2 c e^(−kx)[√x/k+1/(2√x k²)] by m≤7e^(−u) and concavity of √u on u≥x. The bound tends to zero, so such U exists; it is fixed prospectively for a desired η, never depends on target configuration.

Let B be labels with A_i>T−S+η and not close. Then Y_i>T+η. For i∈B and t>0, each distance≥σ a implies y_i(t)≤e^(−tσ²/2)y_i(t/2). Integrate the upper trace tail from U to infinity and substitute t=2u:

N^(-1)Σ_B Y_i ≤ p[T_U+E_tail]+∫ f_L e_B+∫ f_H e_B,
f_L(t)=c√t 1_{t≤U}, f_H(t)=2√2 c√t e^(−σ²t)1_{t≥U/2},
T_U=c∫_0^U √t m(t)dt≤T.

Thus pη/2≤(α_L+α_H)D+(β_L+β_H)√(pD). Explicit safe coefficients derived by section1 packing bound are

α_L=3 C c U,
β_L²=2 C c² [(2/5) U^(5/2)+(8/3) U^(3/2)+√π U²],
α_H=6√2 C c/(e σ²),
β_H²=16 C c² [Γ(5/2)/(2σ²)^(5/2)+4Γ(3/2)/(2σ²)^(3/2)+2√π Γ(2)/(2σ²)^2].

For α_H use sup t e^(−σ²t)=1/(eσ²); β_H extends the integral down to0 conservatively. Combining with close tags gives the desired linear tail:

Pr_labels(A_i>T−S+η) ≤ K_upper D,
K_upper=K_c+K(α_L+α_H,β_L+β_H,η/2).

In particular threshold T+η works uniformly without even using S≥0; any threshold H1>T is allowed. Constants are finite and explicit; no sampling or target calculation. Threshold η cannot be zero in this argument.

## 4. Fixed-slack clipped deficit also linear

For lower-tail slack η>0, choose U≥11 so that T−T_U≤η/2; explicit sufficient bound 7c e^(−U)[√U+1/(2√U)]≤η/2. For B={A_i<T−S−η}, Y_i^U=c∫_0^U√t y_i≤Y_i=A_i+S<T−η, hence ∫ f_L e_B≤−pη/2. Therefore p≤K(α_L,β_L,η/2)D (no close split needed). For any H>0 put v=max(0,min(H,T−S−η)). Since trace A_i≥0, on complementary tags min(A_i,H)≥v, yielding

overline min(A_i,H) ≥ v−v K_lower D.

If T−S−η≤0 this simply gives zero and no useful baseline; the actual shortest-period scope determines S. This replaces the O(√D) clipped deficit in FORCE §4 by a linear term at fixed slack, not a sharp η=0 limit.

## 5. Consequence and limitations for active denominator derivative

The above is pointwise in each finite configuration and survives averaging over pure/mixed states. In the aggregate field construction, suppose the separately proved negative-curvature/anisotropy step bounds fraction of {A≤H1 but q>H'} by K_aniso D for fixed H1>T and H'>H1 (or the exact ζ-scaled threshold in that construction). Then p_active≤(K_upper+K_aniso)D by section3. Whenever the aggregate field has already proved overline z²≤D/(κ'R² H'^(1/3)) and its active derivative is bounded below by −dconst R z 1_active, weighted Cauchy–Schwarz gives magnitude at most

dconst √[(K_upper+K_aniso)/(κ'H'^(1/3))] D.

Thus the denominator derivative becomes linear D, removing this specific uniform sqrtD obstruction. If anisotropy result only holds in expectation, apply Cauchy–Schwarz jointly to labels and state measure, and replace D in the final bound by E D. The exact anisotropy coefficient and the aggregate Taylor-path inequality are separate dependencies; this note does not independently improve them or claim that an arbitrary q has the required active-set bound. The lower-tail clipped baseline estimate is similarly applicable when normalized denominator and anisotropy clipping are proved separately. The constants deteriorate as η→0 (K contains inverse slack squared, close constants can be large), so this is a rigorous existence/finite quantitative mechanism, NOT an assertion that it beats existing finite QMBL lower bounds or the required coefficient .35997. No numerical gate evaluated; only a fresh fixed-constant prospective design and independent review may test materiality. No phase, long-range crystallization, or finite record claim.
