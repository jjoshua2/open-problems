# Local defect-premium force metric removes the global amplitude defect factor from pointwise descent

Source-only mathematical architecture, 2027-01-01. No target/cell arithmetic, numerical sweep, catalogue record or physical lower bound. This is a different path from tuning the existing worst-case Bmax²D vs inverse-amplitude saturation formula, whose nonwin was established in SHA16102c7b477741c2dde9ac0da456a11a99c8cf7ea651ddeedf2a9ca7a4f8ceca. It uses the independently reviewed/published chart-free actual triangle coverage SHA3770004e129b6105e13b99fc63640923bbfae6393c1edd7df3619aede9514681 and abstract local near-face algebra SHAa33d811799fb87b3768ce58647a461452ca384aec8f281ef9b529049992d3f77, the ideal PSD proof bf3f259a... and independent PASS51fb8431..., and the exact signed weighted Taylor move SHA7c1bdecc703492f1b99138d48ad9d3ee016a096bcc57b3d3c7a26f9865006f91. Physical convention FORCE.md Git blob e0ee9e7c9bf112f69eea49ca979ce12823d3b04c at b76b0f469516082ec24182ee15277fecd8eae90e. The new raw metric is not differentiable across graph membership boundaries: this note establishes only a valid pointwise descent inequality and a structural metric comparison. Smooth majorization/divergence work is separate; no integration by parts with this raw construction.

## 1. Preserve actual field-weighted defects instead of applying Bmax

Use density-one a, λ=6/5, 0<ε<=1/100, p0=a^-3, full actual λ-neighbor graph, restricted near-shell E_sh with radius [a(1-ε),a(1+ε)], good vertices exactly as in chart-free proof (six neighbors, length and angular tolerances), E its good-good edge graph, and actual all-good CCW retained faces. At good i missing slot number m_i=6-degree_E(i) (zero on bad i by convention, since no graph vertex there); μ_e=2-#faces(e) in [0,2] for each E edge. Define F as vertices at distance <=λa from any bad lift, including bad vertices. The actual geometry proved every deficient retained edge, every omitted near-shell edge, and every missing good slot are confined to F (both endpoints of defective edges). No global bound on the bad graph degree. Set
  Rε=6ε/(1-ε)^4, c=10+12Rε+285ε, β=√3/6.
For every periodic real vector field b_i, boundedness is unnecessary for the following algebra. The near-face lemma on good vertices gives
 Q_E<=p0 c sum_good |b_i|²+p0 sum_good m_i |b_i|²
         +2 sum_{e in E}(p_e+βp0) μ_e |b_i||b_j|,              (1)
where p_e=r_e^-3. This is the small edge-specific refinement of its exact missing-cross proof: the absolute H_e norm is exactly2p_e for that edge, rather than the global near-shell 2pmax, and the unpaired skew bound remains2βp0 μ_e|b_i||b_j|. No change to face PSD, diagonal, or perturbation coefficients. Equivalently the original constant pmax could be used for a slightly weaker bound, but literal p_e is more appropriate for a local metric. Apply 2|b_i||b_j|<=|b_i|²+|b_j|² only to these already isolated missing-face terms.

For every remaining unordered pair e not in E, including all short/intershell/far pairs, H_e<=P_e=2p_e u_eu_e^T. Hence its positive difference form satisfies
 sum_{e not in E} (b_i-b_j)^T H_e (b_i-b_j)
 <=2 sum_i b_i^T P_rem,i b_i,
where P_rem,i=sum_{e not in E incident to i}P_e and the relative-pair inequality is valid since P_e PSD. Infinite far sums absolutely converge on distinct fixed periodic configurations. We can safely include own nonzero images for all row tensors and trace denominators: their pair displacement difference is zero, and counting both directed endpoint incidences in positive onsite upper bounds cannot invalidate them. Conversely physical periodic-gradient trace A_phys,i excludes those own images. This distinction matters for any future divergence baseline but not here.

Define the nonnegative local onsite premium
 Γ_i = (p0/2)[c 1_good(i)+m_i]
           +(1/2) sum_{e in E incident to i} (p_e+βp0) μ_e.
Combining (1) and the entire remaining positive form proves the basis-independent, pointwise bound for arbitrary b:
  Q_H(b) <= 2 sum_i b_i^T [P_rem,i+Γ_i I] b_i.                (2)
In particular, choose H>0 and define
  A_lift,i = sum_{all off-origin lifts j} r_ij^-3,
  q_i=max(H,A_lift,i,λmax(P_rem,i)+Γ_i).
Then Q_H(b)<=2 sum_i q_i |b_i|². This is the desired **local defect-premium metric**. The missing-face, slot, and omitted-edge effects have entered the quadratic coefficient of each affected point, not an additive energy slack Bmax² K D. No pmax bound is imposed on singular offshell interactions. Field vectors with small amplitude at a defect automatically multiply the actual small amplitude. No worst-case conversion to a population constant is used in (2).

## 2. Metric premium is local and uniformly comparable to actual inverse-cube trace

For all points outside F, every full star neighbor is good, all retained incident edges have μ_e=0, m_i=0, and no near-shell edge is omitted. Thus Γ_i=p0 c/2 and P_rem,i=P_off,i (positive tensor of off-shell complement of E_sh), so q_i is exactly the intended original signed ideal-shell metric there. It is not globally replaced by a larger arbitrary bound. At bad points E is empty, so Γ_i=0 and P_rem,i equals the complete lift positive tensor. For any good point, even one near defects, q_i is controlled by A_lift,i with universal factor below4:

Let A_E, A_rem be the incident inverse-cube sums over E and its complement, with both endpoint incidences of own-image edge appropriately counted. Let A_om be omitted near-shell sum (subset A_rem) and A_def the retained defective-edge sum (subset A_E). Then A_om and A_def are disjoint. For ε<=1/100, (1+ε)^3<21/20, β<3/10 and c<14 (since Rε<=6/(100*(99/100)^4) and c=10+12Rε+285ε); all elementary bounds uniform, no parameter choice. Every good star has six radii <=a(1+ε), so A_lift>=6p0/(1+ε)^3 at good points. Consequently
 (p0 c/2)1_good <= [c(1+ε)^3/12] A_lift <(5/4)A_lift.
Each missing slot corresponds to exactly one good-bad edge omitted from E, automatically near-shell, so
 (p0/2)m_i <= (21/40) A_om,i.
Using μ_e<=2 and p0<= (1+ε)^3 p_e on E,
 (1/2)sum_{e incident,E}(p_e+βp0)μ_e
 <= [1+β(1+ε)^3] A_def,i <(4/3) A_def,i.
Finally λmax(P_rem)<=2 A_rem. Since A_def⊂A_E is disjoint from A_rem and A_om⊂A_rem,
 λmax(P_rem)+Γ_i <= (5/4) A_lift + (101/40) A_rem +(4/3) A_def
                  <= (151/40) A_lift <4 A_lift.
The loose (151/40)=3.775 is ample. Bad points satisfy the same upper trivially by Γ=0. Hence
  max(H,A_lift,i)<=q_i<=max(H,4 A_lift,i).                    (3)
No exponentially large K_face/degree coefficient even for clustered sites. This comparability is a local scaling statement, not a bound on the derivative of q_i. On nondefect sites the raw intended near-isotropic metric is retained, and the additional positive costs occur only at actual local defects. Own images add common scalar/tensor tails and provide safe comparison; to match the physical A_phys trace baseline later one must subtract their constant self contribution as in FORCE, particularly for small period d.

## 3. Exact descent of standard saturated force with the new metric

Let V be the periodized Coulomb interaction plus background with classical lower N w_*, D=V/N-w_*. At each distinct configuration use g_i=∇_i V (well-defined smooth physical gradient away from collisions; no conditionally summed bare gradients). Pick fixed R>0 and τ>0 with η=2τR<1. Define pointwise
 u_i=g_i/(R q_i^(2/3)), v_i=u_i/sqrt(1+|u_i|²), z_i=|v_i|,
 b_i=R q_i^(-1/3) v_i.
Since q_i>=A_lift,i≥r^-3 for every off-origin neighbor separation r, |b_i|<=Rr for each actual pair, hence |b_i-b_j|<=2Rr. Also
 g_i·b_i=R² q_i^(1/3)|u_i|²/sqrt(1+|u_i|²)
         >=R²q_i^(1/3)|u_i|²/(1+|u_i|²)=q_i|b_i|².
These inequalities use only values of q_i at the initial configuration, not derivatives or continuity. Freeze all b_i during the whole classical move X−τb. Every pair separation stays >=(1−η)r; periodic/collision constraints as in the original signed Taylor proof. Exact weighted ordinary signed Hessian Taylor inequality gives
 V(X−τb)−V(X)
 <= −τ sum_i g_i·b_i + (τ²/2) Q_H(b)
      + τ² [2η/(1−η)] sum_i A_phys,i |b_i|².
Replace the last trace by A_lift,i≤q_i and use (2). Since V(X−τb)≥Nw_*,
  κ' mean q_i |b_i|² <= D,
  κ'=τ−τ²[1+2η/(1−η)]>0.                                   (4)
In particular the old fixed choice τ=1/2,R=1/20 gives κ'=17/76; no new search. The pointwise saturation estimate follows immediately:
  mean |b_i|²<=D/(κ'H),  mean z_i²<=D/(κ' R² H^(1/3)).
There is **no** factor 1+4τ²pmax R² H^-2/3 K_face on the RHS, and therefore no old necessary K_face<390 amplitude-defect obstruction at this descent stage. This is a real architecture change, not a rewrite of its failed numerical constants. The classical move does not require q_i to remain fixed along its whole spatial domain; only the initial chosen b_i is frozen, as in the original source.

## 4. Scope and residual mathematical work

The gain above is exact at pointwise descent for the raw local metric. It does not on its own prove a finite quantum lower. q_i has jumps at near-shell inclusion, star degree/gap tolerance, and face selection; it cannot be used as an IBP test metric without an independently verified locally Lipschitz/smooth majorant preserving the crucial properties (2), (3), and nondefect baseline. In particular a crude uniform majorant max(H,4A_lift) would lose the desired sharp metric baseline. The next challenge is a smooth local defect premium or equivalent soft-face construction that dominates missing slots/face error without hard jumps and controls the extra derivatives in diagonal divergence. This is delegated to the independent smooth/IBP lane rather than duplicated here. Any such majorant q̃>=q gives (4) unchanged at the pointwise descent stage so long as the force is built from q̃ and q̃>=A_lift; it is the divergence, not descent, which is the missing proof.

The new local premium may still be large on defective points. Their density and curvature can harm clipped A_phys/q̃ and the divergence derivative bound; the previous K6 and radial-angle constants may still obstruct quantitative finite materiality. No inference that .35997 is now feasible, no target or energy row. The result replaces one specific worst-case-amplitude bottleneck with a concrete local metric architecture and a uniformly bounded relative-comparability requirement for future smooth majorization. No numerical target, catalogue, publication or external action.
