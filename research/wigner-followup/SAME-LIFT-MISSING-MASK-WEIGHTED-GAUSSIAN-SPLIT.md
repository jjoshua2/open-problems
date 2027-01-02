# Wigner same-lift missing-mask force via weighted Gaussian subset and split GN charges

Source-only new lemma following independently reviewed/published FILTERED-TRACE-ABSOLUTE-INNER-OBSTRUCTION.md (fcd2c7b9 publication reported by root), prior exact finite-clipped source FINITE-CLIPPED-GN-LINEAR-DEFECT-NONWIN.md Git d788f6c63cbb3caf9703d12a632f354fae2f38d3, arbitrary subset source ARBITRARY-SUBSET-TRACE-TAIL.md a58fea41919466219735a5bf4f6cb99f4c465af8, quantitative split primary residual source PRIMARY-GN-QUANTITATIVE-RESIDUAL-SUBSET-CHARGE.md dd888584ac17d09f43c02b415a0b688d012f8ac0, and concave trace filter Git7e5106c392c3dcb8316ac5782aeaea3206007fa3. Same conditional primary Gaussian comparison; all formulae are pointwise at fixed distinct configuration with shortest period d≥r0=H^-1/3 for original GN cap. No catalogue target arithmetic, parameter fit, numerical claim or publication. This gives a distinct bound on the masked same-lift correction, in which only the Fourier part pays the discarded-tag population constant. It does not establish finite materiality or remove cross-lift products.

## 1. Weighted subset extension, Fourier amplitudes
Use original density-one conventions, E_t=L(t)/2≥0, l(t)=2E_t/N, μ(dt)=dt/(a√π√t), ND=∫E_t μ. Periodic full Gaussian g_t(r)=exp(-t r²/a²), minorant f_t, gap h_t=g_t−f_t≥0 with nonnegative Fourier coefficients of f_t. Source split E_t=E_{d,t}+E_{F,t}, E_{d,t}≥0 full unordered gap sum and E_F,t=(1/(2N)) Σ_{k≠0} hat f_t(k)|ρ(k)|². Fourier normalization area N and ξ=2πk exactly as source. Include every period lift, own origin removed only in y_i (nonzero own periods included). The full period Gaussian row is 1+y_i(t). Ideal m(t) omits origin as before.

For any fixed configuration-dependent weights w_i∈[0,1], treated as FROZEN coefficients in every force operation, p2=N^-1 Σ w_i². Layer cake w_i²=∫_0^1 1_{w_i²>s}ds and already proven arbitrary-subset |e_B|≤3l+√[2(1+m)p l] give
    |N^-1 Σ_i w_i²(y_i−m)| ≤ 3l+√[2(1+m)p2 l].
Indeed integrate subset bounds at each s and use Cauchy ∫√p_s ds≤√∫p_s=√p2. Can omit zero-weight s levels; no fixed subset independence or differentiation of weights used.

Define ρ_w(k)=Σ_i w_i exp(iξ_k·x_i), E_{w,F,t}=(1/(2N))Σ_{k≠0}hat f_t(k)|ρ_w(k)|²≥0. By full periodic inverse Fourier identity for f_t, adding nonnegative zero mode, then f_t≤g_t pointwise and w_iw_j≥0,
    E_{w,F,t} ≤ (1/2) Σ_{i,j,λ} w_iw_j f_t(x_j−x_i+λ)
              ≤ (1/2) Σ_{i,j,λ} w_iw_j g_t(x_j−x_i+λ)
              ≤ (1/2) Σ_i w_i²[1+y_i(t)].
Last inequality follows 2w_iw_j≤w_i²+w_j² and exact symmetry (j,i,−λ); origin included once and same-label own images included. This does not assume f_t pointwise nonnegative. It uses positive Fourier and actual pointwise Gaussian minorant, and is valid even if uncapped source labels cluster. Therefore
    E_{w,F,t} ≤ N/2[(1+m)p2+3l+√(2(1+m)p2 l)].
Writing a0=(1+m)p2, √(2a0 l)≤a0+l/2 (square inequality), leads to simple fixed bound
    E_{w,F,t} ≤ N(1+m)p2 + (7/2) E_t.                     (W)
The more exact previous scalar square-root expression can alternatively be retained. If needed the nonnegative Fourier zero contribution subtracted exactly is N hat f_t(0)(mean w)²/2; dropping it above is safely conservative.

## 2. Weighted force at capped tags; direct loss does not pay K_clip
Let I⊆{j:A_j≤H} and v=(v_j) supported I with standard ℓ² norm. For a radial kernel k_t define
    W_{w,k,t,j}=Σ_{i≠j,λ} w_i ∇_r k_t(x_j−x_i+λ).
Coordinate derivative with respect to j is evaluated holding weights fixed. Own same-label lifts have zero total radial gradient by oddness over ±λ; origin gradient at 0 vanishes for smooth Gaussian/minorant, and regularized U at origin is never used. Thus Fourier expressions can include all label-lifts, while real direct expression excludes i=j. No actual derivative of w or masks is taken in W; this is exactly the linear weighted field entering missing-mask correction, not the gradient of an adaptive weighted energy.

Source γ_t=|∇h_t|²/(4h_t) contact-safe and direct row estimate Q_D(t)=2H sup_{r≥r0} r³γ_t(r). Cauchy over all directed distinct-label pairs:
    |Σ_j v_j·W_{w,h,t,j}| ≤ 2 (Σ_{j∈I,i≠j,λ} h_t)^(1/2)
                                      (Σ_{j∈I,i≠j,λ} w_i² γ_t |v_j|²)^(1/2)
                          ≤ 2√(E_{d,t} Q_D(t))||v||.
The first sum ≤2 E_{d,t} by exact ordered/unordered count, since h_t≥0 (any own-image constant is nonnegative). Second sum ≤ H sup r³γ_t ||v||² using w_i≤1 and capped j row of the TRUE trace A_j; all distinct-label distances≥r0. No assumption on uncapped i geometry, no discarded-population factor in the direct piece.

Fourier kernel f_t: express the same field tested against v as twice real part of the c_t(k)=hat f_t(k)/(2N) pairing of ρ_w with i Σ_j (ξ·v_j) exp(iξ x_j). Cauchy gives ≤2√(E_{w,F,t} G_F,t(v)), no derivative of weights. Source capped Fourier Gram norm uses
    Q_F(t)=1/2[||D² f_t(0)||+(H+S_per) sup_{r≥r0}r³||D² f_t(r)||],
including own origin and own images, so ≤2√(E_{w,F,t}Q_F(t))||v||. Thus weighted full Gaussian g_t=h_t+f_t field obeys
    ||1_I W_{w,g,t}|| ≤2√(E_{d,t}Q_D(t))+2√(E_{w,F,t}Q_F(t)).
This separated bound is different from bounding all weighted force by raw pair magnitudes or Schur directly; positivity of actual direct gap charges E_d, and weighted Fourier amplitude is controlled by primary subset defect. No independent pair-image simplification.

## 3. Positive regularized same-lift mixture and integrated correction
For exponential filter prior Uε(r)=3∫_{r²}∞ s^-3/2(s+ε²)^-5/2 ds, positive Gaussian mixture Uε=∫ vε(t) g_t dt, 0≤vε≤t²/(2a⁶), and h_Coulomb(r)∇yε(r)=∇Uε(r). (h_Coulomb pair Hessian distinguished from h_t direct Gaussian gap.) The missing-mask vector exactly
    W_j=Σ_{i≠j,λ} w_i ∇Uε(x_j−x_i+λ), w_i=1−S_i.
For fixed distinct configurations finite absolute differentiated image sums allow the Gaussian integral termwise; weights remain frozen, no own-label singularity. Let
    Mε=a√π∫_0∞ vε(t)²√t [√Q_D(t)+√((7/2)Q_F(t))]² dt,
    Bε=∫_0∞ vε(t)√[(1+m(t))Q_F(t)] dt.
Use E_d,t≤E_t and (W) plus √(x+y)≤√x+√y. Integrate scale norm; Cauchy against μ yields exact bound
    ||1_I W|| ≤ 2√(ND)√Mε + 2√(N p2) Bε.                (M)
No double count of energy is hidden: the two E_t-linked terms are summed in [√Q_D+√(7Q_F/2)] inside the square. If desired Mε≤(9/2)a√π∫ vε²√t Q_H=(9/32)C_U (Q_H=Q_D+Q_F). Finiteness of Mε follows prior ∫ t^(9/2) Q_H finite. Bε finite near t=0 by vε=O(t²), m≤4/t+2√π/√t, source ∫_0^1 t^(3/2)Q_H finite and elementary Cauchy; high t exponential decays of Q_F from source make the polynomial v majorant integrable. Critically Bε uses only Fourier residual Gram, with the primary high-scale f_t suppressed, while direct radial short-scale contribution is priced by E_d rather than discarded fraction.

Previous masks give p2≤K_clip D because 0≤1−S≤1 and support only discarded/transition tags. A stronger weighted p2 bound may be obtained from layer-cake mask thresholds rather than full support count but not needed. D=0 implies p2=0, integrated force bound zero. The actual missing-mask term in previous same-lift decomposition is +B Σ_j d_j g_j·W_j, with d_j=4 C_j³ other masks χ', |d_j|≤15 C_j/(2Δ), I transition support capped. Using ||Cg||≤2√(LND), (M) gives absolute per-particle cost
    C_miss,mixed D, where
    C_miss,mixed = (30 B/Δ)√L [√Mε + √K_clip Bε].
Replace prior coarse geometric Schur cost C_miss,geom=(15 B/Δ)√(2028/5) H^(7/3)√(L K_clip) by min(C_miss,geom,C_miss,mixed), both rigorously valid under same hypotheses. Unweighted signed main term prior cost (15B/(2Δ))√(L C_U)D remains, as does separate full distinct-image cross product bound. No replacement of the unrelated derivative-on-raw-J source coefficient. No assertion the mixed coefficient is uniformly smaller; it genuinely changes dependence, with K_clip entering ONLY Fourier coefficient Bε, not direct/high-scale charge and no geometry-column prefactor 2028/5 for the mixed option. Thus provides testable improvement of remaining masked same-lift correction rather than parameter fitting of vetoed absolute coefficient. A target-free ratio check for complete newly combined coefficient is needed before any catalogue attempt. No finite energy improvement, phase, or actual signed cross-image cancellation claim. Fresh independent mathematical review requested.
