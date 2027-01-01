# Smooth radial shell loss absorbed in force metric; direct radial derivative charge (source-only)
Conditional mathematical reduction, 2027-01-01. Distinct from adjacent-star geometric coverage and oriented-triangle local PSD. Uses exact prior FORCE Git e0ee9e7c9bf112f69eea49ca979ce12823d3b04c, signed weighted Taylor SHA7c1bdecc703492f1b99138d48ad9d3ee016a096bcc57b3d3c7a26f9865006f91 and independent84286a8c..., directed T2≤58000D SHA7654b80c... independent39a69f79..., exact shell local PSD bf3f259a..., near-face algebra a33d8117... . No target, finite coefficient, energy or phase inference. The assumed hard-shell signed bound below still requires actual independently reviewed geometric face coverage; this reduction neither differentiates it nor asserts its constants have been achieved.

## 1. Smooth shell weight and smooth compensation for its signed removal
Use dimensionless squared separation s=r²/a², p0=a^-3; D=V/N−w(A)≥0, same full regular self and density-one period convention. All pair Hessian sums use other-label images, own nonzero translates have constant self contribution and displacement difference zero; prior directed T2 including own translates safely upper-bounds any other-label sum. Suppose fixed sharp radial shell E has all its s within |s−1|≤b_s, 0<b_s≤1/4, contains the full narrower |s−1|<δ shell for fixed 0<δ≤b_s, and exact signed estimate on it
 Q_sh=N^-1 Σ_{e∈E}(B_i−B_j)^T H_e(B_i−B_j)
 ≤p0 c_sh overline|B|² + C_sh Bmax² D,
for any periodic vector values |B_i|≤Bmax. c_sh and C_sh assumed given externally (e.g. local oriented-face geometry). No differentiability of E or choice of triangles required, and E need not itself be smooth. Fixed shell support membership necessary; if E omits arbitrary physical edges within w>0 the estimate below needs a separate positive correction for those edges.

Define smooth compact radial weight
 w(s)=[1−((s−1)/δ)^2]_+^2, 0≤w≤1,
which is C¹ across cutoff, w(1)=1, vanishes at |s−1|≥δ. Exact |w'|≤4|s−1|/δ² and 1−w≤min(1,2(s−1)^2/δ²). Let χ_b(s)=1 for |s−1|≤b_s; 0 for |s−1|≥2b_s; between put x=(|s−1|−b_s)/b_s and χ=1−3x²+2x³. C¹, derivative norm≤3/(2b_s), 0≤χ≤1. Define smooth loss envelope ℓ(s)=(1−w(s))χ_b(s). On shell E, ℓ=1−w, globally 0≤ℓ≤min(1,2(s−1)^2/δ²); support |s−1|≤2b_s≤1/2, ℓ(1)=0. Derivative 
 |ℓ'|≤(11/2)|s−1|/δ²:
 the w derivative gives 4|s−1|/δ²; χ derivative supported at |s−1|≥b_s≥δ so ≤(3/2)|s−1|/δ². No discontinuous hard shell or nearest-neighbor derivative in test field.

For P(x)=2xxᵀ/r^5, H(x)=r^-3(3uuᵀ−I), define smooth site sums over other-label images
 A_i=Σ r^-3, P_off,i=Σ(1−w(s))P(x), A_loss,i=Σℓ(s) r^-3.
A_loss is not physical potential; a compensating onsite scalar only. The weighted signed shell Q_w=mean unordered Σ w(s) BdiffᵀH Bdiff is supported in E. Since −H≼r^-3I, the **signed** removal from Q_sh is upper-bound by
 Q_w−Q_sh≤N^-1 Σ_{e∈E}(1−w)r^-3 |B_i−B_j|²≤2 overline A_loss,i |B_i|²,
using relative square and exact endpoint incidence. The complement signed Q_off≤same positive P complement ≤2 overline B_iᵀ P_off,i B_i. Thus define
 q_i=max(H0,A_i,λmax(P_off,i)+p0 c_sh/2+A_loss,i), H0>0.
Then Q_full=Q_w+Q_off≤2 overline q_i|B_i|² + C_sh Bmax² D. This is a pointwise decomposition of the original full Hessian quadratic. The additional A_loss onsite metric **absorbs the taper's entire signed-removal penalty**, without a new C·Bmax²D inverse-amplitude defect coefficient. Compare naive alternative: paying attenuation directly by Bmax²D would add up to4 pmax(58000)/δ² to C_sh. No such addition here. Original geometric C_sh remains; not claimed small.

## 2. Exact weighted Taylor descent, fixed field and no shell derivatives
Use FORCE field with q instead of Q:
 u_i=g_i/(R q_i^(2/3)), v_i=u_i/sqrt(1+|u_i|²), z_i=|v_i|, B_i=R q_i^-1/3 v_i.
Then q≥A gives |B_i|≤Rr for every separation involving i and another label, g_i·B_i≥q_i|B_i|², uniform Bmax=R H0^-1/3. Move along X−tB(X) with initial field fixed, η=2τR<1. Prior exact signed weighted Taylor formula uses full initial Hessian and path derivative estimate (no differentiation of weights/graph): remainder beyond linear ≤τ² Q_full/2 +τ² c_move overline A_i |B_i|², c_move=2η/(1−η). This is per particle and preserves original smooth Coulomb force. Therefore κ'=τ−τ²(1+c_move)>0 gives
 κ' overline q|B|² ≤ [1+(τ²/2) C_sh Bmax²]D.
Set κ_eff=κ'/[1+(τ²/2)C_sh R² H0^-2/3]. Then overline |B|²≤D/(κ_eff H0), overline z²≤D/(κ_eff R² H0^(1/3)). Only assumed original shell geometric loss in κ_eff, taper removal is already in q; smooth weights never moved/shaped along path when computing physical force.

## 3. Direct radial derivative loss, not weighted bad-tag count
Let E_i=Σ_{other-label images, s≤3/2}(s−1)², all dimensionless, mean E_i≤T2≤58000D. Smooth q is locally Lipschitz away tagged poles. For fixed tagged-coordinate direction, ||dP||≤6 r^-4 |dx| (in radial frame directional derivative 2r^-4[[-3α,β],[β,0]], norm=r^-4[3|α|+sqrt(9α²+4β²)]≤6 r^-4 sqrt(α²+β²)); similarly |d(r^-3)|≤3 r^-4|dx|. Since |∇s|=2r/a², product derivatives from shell w and ℓ obey
 ||(∇w)P||≤4s |w'| r^-4≤16(1+δ)δ^-2 |s−1|r^-4,
 |(∇ℓ)r^-3|≤2s |ℓ'|r^-4≤11(1+2b_s)δ^-2 |s−1|r^-4,
supported within s≤3/2. For A_loss base derivative, ℓ≤min(1,2(s−1)^2/δ²)≤√2 |s−1|/δ, hence base derivative ≤(3√2/δ)|s−1|r^-4. All three coefficients sum ≤40/δ²: with δ≤b_s≤1/4 and √2<3/2 gives 20+16.5+1.125<40. P_off base derivative bounded by6 Σ r^-4≤6 A_i^(4/3); ∇A by3 A_i^(4/3). For radial-dependent terms use q≥A_i, so r^-1≤q^(1/3). Then
  Σ_{s in support} |s−1| r^-4 / q^(4/3)
  ≤ Σ_{s in support} (r^-3/q)|s−1|
  ≤ sqrt[Σ(r^-3/q)(s−1)^2] ≤ sqrt(E_i).
The middle is weighted Cauchy with sum weights≤1 (not point-count or hard exceptional labels). Directional λmax derivative≤operator-norm matrix derivative via Rayleigh max Lipschitz; |∇q| normalized a.e. bound
 |∇_i q_i|/q_i^(4/3) ≤6 1_{q_i>H0} + (40/δ²) sqrt(E_i).
At q=H0 derivative zero a.e. on level set by Lipschitz chain rule; ties among active branches respect same bound. Uniform absolute version also holds by replacing weighted sqrt E with max support |s−1|≤2b_s, giving ≤6+80 b_s/δ² independent of point cluster. Near collision, bounded field |B_i|≤Rr extends zero at tagged poles. For fixed other positions remove small disks about finitely many poles; boundary integration term O_N(radius) by bounded field vanishes, same diagonal weak derivative/Fubini as FORCE, no singular measure. No need to differentiate h_i, neighbor selection, face weights, or hard six-star assignments.

Exact FORCE chain rule with q:
 ∇_i B_i=√(1−z²)/q (I−vvᵀ)M_i − R/(3q^(4/3))(3−2z²)v(∇_i q)^T.
Since ||M_i||≤2A_i≤2q, trace estimate unchanged yields
 div_i B_i ≥ A_i/q_i −(5/2)z_i² −6R z_i 1_{q_i>H0} −(40R/δ²) z_i sqrt(E_i).
The last term needs no tag-count/regularity threshold. Cauchy and pointwise descent give
 (40R/δ²) overline z_i sqrt(E_i)
 ≤(40/δ²) sqrt[58000/(κ_eff H0^(1/3))] D.
Same for state/mixed expectation using CS jointly across labels and configurations, replacing D by Dbar; independent bound on diagonal derivatives permits original weak integration by parts and upper divergence 2√(Dbar K/(κ_eff H0)) with full kinetic K. No extra kinetic term. Only base active derivative 6R z indicator q>H0 remains to be controlled; may use separate sharper off-shell/trace angular active control, not solved here.

## 4. Added loss baseline is itself linear radial charge
A_loss support s≥1−2b_s≥1/2, let p_loss=p0(1−2b_s)^−3/2. Since ℓ≤2(s−1)^2/δ²,
 overline A_loss≤(2p_loss/δ²) T2 ≤116000 p_loss D/δ².
Compare q_base=max(H0,A_i,λmax(P_off,i)+p0 c_sh/2) and q_aug=q above. q_aug≥q_base and ≤q_base+A_loss; A_i≤q_base, q_aug≥H0. Thus
 A_i/q_base−A_i/q_aug ≤A_loss/H0,
so smooth compensating metric costs at most116000 p_loss D/(H0 δ²) in the mean clipped baseline, not an inverse-amplitude descent loss. On perfect triangular reference w=1 at s=1, ℓ=0 there and all next shell distances s≥3 outside ℓ support, hence no ideal added baseline loss from A_loss. This is a strict structural distinction from paying the signed taper by uniform amplitude in C_sh.
 
Scope: conditional full force descent and direct radial derivative/baseline-loss reductions, yet no complete finite coefficient rescue. 1/δ² and T2 bound still large, original geometric C_sh still enters κ_eff, and actual baseline / base active derivative plus off-shell angular metric estimates remain open. The earlier sufficient-formula obstruction is not automatically removed. No target, numerical tuning, physical energy, phase, or long-range order claim. Independent mathematical verification required.
