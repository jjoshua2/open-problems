# Finite clipped Gauss–Newton Hessian moments: linear-defect divergence bound and a rigorous conservative nonwin

January 2, 2027. Mathematical follow-up to the independently reviewed [harmonic trace theorem](PRIMARY-GN-MATRIX-BLOCK-HARMONIC-TRACE-DILUTE-LOWER.md) and the separately established [full harmonic limit](../spin-phonon/phonons/THEOREM.md). This is a finite inequality using actual Hessian trace moments, not another evaluation of the harmonic coefficient. It removes the particular square-root state-defect derivative loss but does not give a competitive finite energy floor. Independent mathematical review of the core corrected derivation PASS, SHA-256 `7b336f4ba5433778f2375bf1282ebd45a47c518f7954429a0b61b7f6dccb5cec`; exact corrected derivation SHA-256 `5f8f9ac827684f4782b4fbadda543698bb7e453b1f5d6bd2a8809737743960ca`. Conditional on the cited primary Gaussian comparison. No new target arithmetic, energy endpoints, phase assertion or leaderboard result.

## 1. Source and normalization

Source snapshot [b997c6c5](https://github.com/jjoshua2/open-problems/tree/b997c6c5f795005259b7ba1e128b2da22fbf89ff/research/wigner-followup). Use [primary LP Gauss–Newton identity](PRIMARY-LP-GAUSS-NEWTON-FORCE-METRIC.md) (see linked source snapshot), [actual quantitative residual subset theorem](PRIMARY-GN-QUANTITATIVE-RESIDUAL-SUBSET-CHARGE.md) (see linked source snapshot), [trace subset lemma](ARBITRARY-SUBSET-TRACE-TAIL.md), [RIGIDITY](../wigner-gaussian/RIGIDITY.md), and the pinned [primary OpenAI Gaussian construction](https://github.com/openai/math/tree/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Analysis/Triangular). The current finite [signed split](finite/README.md) uses a different proof and has already spent its kinetic energy; do not add a harmonic floor to it.

Density-one planar coordinates, triangular nearest spacing a, ell=sqrt(pi) rs, shortest period d, D=V/N−w_A, K=mean squared quantum gradient. Physical energy per electron is w_A/ell + δ/ell with δ=E D+K/(2ell). Distinct configurations use true g=∇V, J=∇²V. Diagonal block trace A_i=Σ_{j≠i,λ}r^-3 excludes own-label images. Source Fourier row bounds instead use A_lift,i=A_i+S_per, where S_per=Σ_{λ≠0}|λ|^-3≤19/d³ by radius-d/2 disk packing and layer integration. This own-image correction is essential in the Fourier subset constant and scale Gram bound below; direct and coordinate derivative bounds may use A_i because same-label images are constant.

The primary nonnegative Gaussian defect at scale t is E_t=L(t)/2, with μ(dt)=dt/(a√pi√t), ND=∫ E_t μ. Write γ_t=h_t′²/(4h_t) with the source continuous contact prescription, and f_t for the actual radial Schwartz minorant. For arbitrary vectors v, scale GN gives |∇E_t·v|²≤4E_t G_t(v). After integration with the actual nonnegative residual premium P_i, the known full bound is |g·v|²≤4ND[vᵀJv/2+Σ P_i|v_i|²]; the bracket is nonnegative.

## 2. Clipped finite matrix force

Choose smooth scalar product masks C_i∈[0,1] supported on A_i≤H, P_i≤η and flat one outside a declared discarded tag set of fraction ≤K_clip D. The cited trace and quantitative GN premium subset theorems provide such masks with explicit but conservative constants. Trace cap mask is flat below H0<H. Direct local energy mask is flat below L0=L1/2 and zero from L1=η_d²/(4HC_d), Fourier premium mask is flat below F0=η_F/2 and zero from F1=η_F, η=η_d+η_F. All transitions use the decreasing quintic with derivative maximum 15/(8 times transition width). The derivative envelopes of the source give a full-coordinate derivative sum bound B_C:
```
B_C = (15/8)[12 H^(4/3)/(H−H0)
      + 8 sqrt(L1 H C_gamma)/(L1−L0) + 2 H C3/(F1−F0)] .
```
Omit the direct term if C_d=0. Use corrected C_F(H+S_per) in K_clip; C3 derivative has no own-image derivative.

Let W=C², S=C⁴ (site-block diagonal); M=WJW, R=M/2+ηI, L=2H+η. The GN nonnegative bracket implies R≽0; row sums of WJW are bounded by 4H, hence R≼LI. Set p(x)=a_p−b_p x=(3−x/L)/(2√L), which satisfies xp(x)^2≤1 on [0,L]. Then F=W p(R)Wg obeys ||F||²≤4ND: apply the GN inequality to v=W p(R)^2Wg. Separately ||Cg||,||Sg||≤2√(LND), by the same GN bracket applied on the first-mask support. No descent move or amplitude/force cutoff is required.

Define m1=Tr M/N, m2=Tr M²/N, A=a_p−b_pη, B=b_p/2. Exactly F=A Sg−B SJSg. Derivative on g gives N(A m1−B m2). For finite planar Hessian, Q_i=Σ r^-3 exp(2iθ), b_ij=Σ_λr_ij^-3 and Q_ij the signed complex angular sum over images of j:
```
N m1 = Σ_i W_i² A_i
N m2 = Σ_i W_i⁴ (A_i²/2+9|Q_i|²/2)
     + Σ_{i≠j} W_i² W_j² (b_ij²/2+9|Q_ij|²/2).
```
These exact matrix identities allow finite row/near-shell bounds rather than global lattice development or harmonic block asymptotics.

## 3. New linear state-defect derivative control

Require d≥r0=H^-1/3. On any set I of tags A_i≤H, vectors supported in I satisfy G_t(v)≤Q_H(t)||v||², where
```
Q_H(t)=2H sup_{r≥r0} r³γ_t(r)
  + 1/2 [||D² f_t(0)||+(H+S_per) sup_{r≥r0} r³||D² f_t(r)||].
```
The direct estimate uses the unordered endpoint pair bound, and the Fourier Gram is bounded by absolute rows including the origin and own-image term. Use the source contact-safe γ majorant. The actual source derivative envelopes make ∫ t^(3/2) Q_H(t)dt finite: large t has exponential decay away from the origin and small t has the explicit reciprocal branch plus Gaussian scaling. These are explicit unevaluated source integrals, not numerical smallness assumptions.

With c=1/(a³ Γ(3/2)), total inverse-cube trace A_tot=Σ A_i satisfies ∇A_tot=2c∫√t∇E_t dt. Same-label period terms and reference rows are constants; differentiated inverse-cube integral is absolutely summable at fixed distinct configuration. Scale GN duality and Cauchy give
```
||1_I ∇A_tot||² ≤ C_A ND ,
C_A=16 c² a sqrt(pi) ∫_0∞ t^(3/2) Q_H(t)dt.
```
For the frozen weights S_i, let A'_j=Σ_i S_i ∇_j A_i on j∈I. Then A'_j=∇_j A_tot−Σ_i(1−S_i)∇_j A_i. The derivative matrix restricted to capped rows has row norm sum≤6H^(4/3), column sum≤46H^(4/3): capped source lifts are r0-separated; disk packing gives Σr^-4≤(43/3)H^(4/3), and own diagonal costs at most 3H^(4/3). Thus
```
||A'|| ≤ [sqrt(C_A)+sqrt(276 K_clip)H^(4/3)]sqrt(ND).
```
The derivative on J in div F contracts exactly to −BΣ_j S_j g_j·A'_j by symmetry of third derivatives and Tr J_ii=A_i. All mask-derivative terms are supported on transition tags of fraction ≤K_clip D; product rule, capped Hessian row/column bound 4H, and GN force norms therefore give
```
div F/N ≥ A m1−B m2−C_div D,
C_div=8 B_C(|A|+8BH)sqrt(L K_clip)
      +2B sqrt(L)[sqrt(C_A)+sqrt(276 K_clip)H^(4/3)].
```
Consequently, in a normalized quantum state, integration by parts and ||F||²≤4ND imply A E m1−B E m2−C_div E D≤4√(E D K). For fixed finite N the masks vanish near affected collisions; the source weak derivative justification applies. This corrects the earlier crude sqrt(D) derivative loss. The full source constants have not been evaluated.

Suppose certified row bounds imply A m1−B m2≥t−uD with t>0, u≥0. Put C=u+C_div. Optimizing C x+4√(2ell x(δ−x)) over x∈[0,δ] gives the exact necessary condition
```
t ≤ δ/2 [C+sqrt(C²+32ell)].
```
To exclude states with δ≤δ*, equivalent strict gate is t(t−Cδ*)>8ell δ*² (t>0). Kinetic energy is included once.

## 4. Conservative formula cannot beat the present catalogue

The already published [finite coefficient diagnostic](AGGREGATE-FINITE-DIAGNOSTIC.md) (Git `f63f1787285ce7941de7b0918446fbd68ff5db4a`) records required c*≥0.35997 on all 73 finite HEG2D rows, rs≤75. Subsequent monotone lower improvements cannot decrease that requirement. For every row δ*=sqrt(pi)c*/sqrt(rs)>1.77·0.359/9>0.07. This uses the published global diagnostic, not newly computed individual endpoints.

For the displayed conservative coefficient, B_C≥(45/2)H^(1/3), L≥2H, t≤A min(H,T), T<9. The cited trace-tail construction includes K_close≥β_c²/g²≥4a√pi√12=:K0, since J≥11 and 0<g<1. Thus K_clip≥K0. A>0 here by formula. Even discard u and every C_div term except the first |A| term:
```
t/C_div ≤ min(H,T)/(180 H^(5/6) sqrt(2K0))
         ≤ T^(1/6)/(180 sqrt(2K0)) < 1/840 .
```
The last strict bound uses a>21/20, sqrt(pi)>177/100, sqrt(12)>17/5, so K0>49/2; T^(1/6)<3/2. The maximizer of min(H,T) H^-5/6 is H=T. Since δ*>0.07≫1/840, even t−Cδ*>0 is impossible with the displayed sufficient constants. This is a parameter-uniform nonwin for this conservative proof formula, not a physical no-go. Do not evaluate target-row scores or optimize these constants merely to repeat the veto.

A further source-only symbolic strengthening (pending separate independent check): if K_close were deleted entirely, the zero-loss gate t>δ*√(8ell) and t≤3T/(2√(2H)) would force H<9T²/(64π^(3/2)c*²)<16. The prior finite FORCE period guard d>3a gives S_per<1; trace slack η_u≤H0−T+S_per<17. The remaining upper-tail K≥4β_L²/η_u², with U≥22 and β_L²≥2 C_0 c² (2/5) U^(5/2)>1161 (C_0=2a√pi>3 and c>1/2), still gives K>16. Same algebra produces t/C_div<1/600, far below 0.07. Merely replacing the close-tag estimate is therefore not likely to rescue the original upper-tail machinery; this auxiliary sharpening is not part of the independently reviewed core.

## 5. Distinct next route: use trace-force cancellation also in mask derivatives

For the outer derivatives of the trace mask, ∇_i A_i=(1/2)∇_i A_tot exactly by pair symmetry. Instead of a uniform B_C and transition fraction charge, apply the new primary projected trace-force bound directly. The combined two outer trace-mask groups then cost at most
```
[15 sqrt(L C_A)/(2(H−H0))] (|A|+4BH) D .
```
This removes the close-tag population constant from those groups. Premium-mask derivatives are separate. The inner trace-mask term contracts J_ij with ∇_i A_j. Its diagonal piece is again trace-force controlled. For i≠j, the same lifted pair contribution is a signed inverse-seventh-power force (J_ij=−h(r), ∇_i A_j=+3u/r⁴, product −6u/r⁷=∇_j r^-6 for that lift). An analogous primary scale charge for gradient of total inverse-sixth moment has weight t^(9/2)Q_H in its Cauchy integral, finite by the same tails. However the full periodic product contains distinct-image cross terms and mask-weighted incidence, so this observation is not a proof of the full inner derivative. A distinct route must handle that cancellation or find a different field avoiding it and improve the actual upper trace/premium losses. No numerical finite endpoint follows from the partial sharper calculation.
