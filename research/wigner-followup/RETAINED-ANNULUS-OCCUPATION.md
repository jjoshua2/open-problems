# Wigner retained-annulus angular count and weighted disk subtraction (separate candidate lemma)

Source-only follow-up to subharmonic retained far-tail lemma fca9360944564697669653ecd9a44296ed676939c52affc28d0e7ae4df51a8ae and weighted arbitrary-subset trace-tail e7597fe8..., independently checked Gaussian RIGIDITY/FORCE. No catalogue or target numerical evaluation; no finite energy or phase claim. The purpose is an explicit conditional route to control intermediate-shell angular occupancy without the huge strict-regular-patch K_deg tradeoff.

## 1. Rotation-free angular packing bound in one retained annulus

Thin close labels as before, pairwise retained lift separation >σa, h=σa/2. Consider the retained off-origin neighbors of any tag in annulus [r_-,L), with r_-=σa, L=λa, σ<λ<2σ. For two such neighbors r_i,r_j, mutual distance≥σa and |r_i−r_j|≤(λ−σ)a. The cosine law gives their smaller circular angle at least

δ=2 arcsin sqrt[(σ²−(λ−σ)²)/(4λ²)]>0.

Thus centered angular arcs of length δ around the n retained annulus directions θ_j have disjoint interiors. Integrate exp(2iθ) over these arcs: integral sinδ Σ exp(2iθ_j); total integral over circle zero, so absolute value≤complement length 2π−nδ. Therefore n≤Nmax=floor(2π/δ) and

|Σ exp(2iθ_j)|≤(2π−nδ)/sinδ.

For P_ann=Σ2r_j^-3 u_j u_j^T, positive weights≥L^-3 give λ_min(P_ann)≥L^-3[n−|Σexp(2iθ_j)|]≥

L^-3 max(0,n−(2π−nδ)/sinδ).

This lower is monotone in n and exact orientation-independent. No lattice alignment, cyclic near-regular star, graph radius, or K_epsilon needed. Every weight is handled by Loewner positivity, not by an incorrect weighted angular cancellation assumption. To be nontrivial at n≥n0 requires n0(δ+sinδ)>2π.

## 2. Stronger retained-disk subtraction for an annulus near the tail cutoff

For any unit e, f_e=e^T P e=(1+cos2θ)r^-3, Δf_e=(9+5cos2θ)r^-5=5r^-2 f_e+4r^-5 and Δ² f_e=(225+105cos2θ)r^-7>0. For an entire radius-h disk centered at r>h, the exact circular mean derivative M'(s)=(2πs)^-1 ∫_{disk_s}Δ f_e≥(s/2)Δf_e(center), since Δf_e is subharmonic. Integrating circle then disk means yields mean_disk f_e≥f_e(center)+(h²/8)Δf_e(center). Thus, Loewner-wise,

(πh²)^-1 ∫_{disk}P ≥ [1+5h²/(8r²)]P(center)+[h²/(2r⁵)]I.

This sharpens the earlier mere subharmonic mean, and requires no explicit special-function table. To subtract inner retained disks from the exterior region {|y|≥L−h}, annulus centers satisfy r≥r_- and w=L−r_-<2h. Portion of disk inside |y|<L−h lies in cap with radial displacement <w−h. Its area≤∫_0^w 2√(2hs−s²)ds≤(4/3)√(2h)w^(3/2). Also r_->h, so on this cap ||P||≤2/(r_-−h)^3. Define

F=1+5h²/(8L²), b_iso=h²/(2L⁵), b_cap=2[(4/3)√(2h) w^(3/2)]/[πh²(r_-−h)^3].

Subtract full disk lower mean less cap upper norm. Retained disks mutually disjoint; exterior integral upper exactly C_L=2/[h²(L−h)] I from previous tail lemma. Consequently for each tag

P_tail,ret(L) ≼ C_L I − F P_ann − n (b_iso−b_cap) I.

In particular whenever n≥n0, λmax(P_tail,ret)≤C_ann where
C_ann=max(0,C_L−F L^-3 max(0,n0−(2π−n0δ)/sinδ)−n0 b_iso+Nmax b_cap).
If this exceeds C_L revert to the unconditional C_L. This is an exact algebraic lever from occupied narrow annuli; cap loss scales w^(3/2), rather than discarding near disks by an O(1) slack. To provide meaningful angular subtraction one still needs sufficient annular occupancy with defect control.

## 3. Conditional weighted annular count bound with no K_deg

Consider only retained tags, so all their off-origin retained neighbors have r≥σa. Let n_i be their retained count in [σa,L). Choose a predeclared compact t interval J=[t0,t1], t0>0, t0(L−h)^2/a²≥1. Then Gaussian g_t(y)=e^-t|y|²/a² is subharmonic on every retained disk centered at distance≥L: Δg_t=4(t/a²)(t|y|²/a²−1)g_t≥0 throughout. Thus far retained Gaussian sum ≤

G(t)=a²/(h²t) exp[−t(L−h)^2/a²]

by disk mean and exterior integral. Inner count n_i contributes at most n_i e^-tσ². The removed close-neighbor Gaussian sum y_i^C has global average equal to N^-1 sum of y_j(t) over close labels (reverse periodic incidence), including off-origin images as in prior tail lemma.

Suppose a fixed integer n0 and compact J have positive exact gap

g_* = inf_{t∈J} [m(t) − (n0−1)e^-tσ² − G(t)] >0.  (radial occupation gate)

This gate is purely triangular radial reference and geometric envelope, not a target computation. Use explicit lower triangular shell sum for m if desired. Let B retained tags with n_i<n0. For t∈J, y_i(t)≤(n0−1)e^-tσ²+G(t)+y_i^C(t), hence p_B g_* |J|≤−∫_J e_B+∫_J overline y^C. Apply previous arbitrary-subset Gaussian weighted bound with f=indicator_J:

α=3 C√t1, β²=2 C∫_J(1+m(t))√t dt, M_J=∫_J m(t)dt, C=2a√π.

As p_C≤K_c D, the removed contribution integral ≤(K_c M_J+α+β√K_c)D. Therefore
p_B g_* |J| ≤(2α+K_c M_J+β√K_c)D+β√(p_B D),
so p_B≤K(2α+K_c M_J+β√K_c,β,g_*|J|)D with the exact quadratic K from prior lemma. Add p_C for all tags. This controls occupancy defects linearly using only fixed close-tag K_c and direct weighted rows, no huge graph regularity/patch path count. Combine with previous removed tensor-tail K_bad and sections1–2:

overline[(λmax P_tail,all(L)−min(C_L,C_ann))_+] ≤ [(C_L−min(C_L,C_ann))(K_c+K_count)+2K_bad]D.

For all tags outside the occupancy failure set, use C_ann, others unconditional C_L; removed close-label traces charged linearly as proved earlier. Exact conditional angular subtraction and defect-weighted route if radial gate positive with useful constants.

## 4. Genuine remaining gate and a sharper radial subtraction path

The crude packing Gaussian G loses much at near-first-shell cutoff. Example fixed symbolic diagnostic σ=9/10, λ=6/5, n0=5 (parameters with potentially positive angular occupancy lower if five retained near neighbors): subharmonic requirement t≥16/9. In that entire range the crude gap cannot be positive. By pinned triangular shell counts N_k≤16k for k≥3, q=e^-t<1/5, m(t)e^t≤6+16q²(3−2q)/(1−q)^2≤6+75q²<9. Meanwhile [4e^(-tσ²)+G(t)]e^t=4e^(19t/100)+(400/81)e^(7t/16)/t >4+(175/81)e>9, using e>5/2 and the exact minimum of exp(bt)/t at 1/b. Thus this straightforward radial gate provably fails for that narrow annulus; do not claim it works or optimize the dead cap on target.

A stronger radial gate uses the same occupied-inner-disk subtraction for Gaussian far integral. For each retained annulus disk radius h centered at distance r∈[r_-,L), its complete Gaussian mean is

(2/h²)e^(−t r²/a²) ∫_0^h ρ e^(−tρ²/a²) I0(2t rρ/a²)dρ,

where I0(z)=Σ_{k≥0}(z²/4)^k/(k!)², positive series (derive directly by averaging exponential over circular angle). Use r≤L in leading exp and r≥r_- in each positive I0 term; subtract inner-cap Gaussian integral bounded by cap_area/(πh²) exp[−t(r_-−h)^2/a²]. This yields explicit nonnegative uniform lower g_sub(t) (max with zero) for the contribution of each occupied annulus disk in the exterior region. Thus far retained Gaussian ≤G(t)−n_i g_sub(t), and deficient n_i≤n0−1 gives total retained ≤G(t)+(n0−1)max(0,e^-tσ²−g_sub(t)). Replace only the radial gate expression in section3 with this sharper one. Exact elementary positive-series lower and cap upper, no occupation assumptions beyond annular count. The question whether a fixed interval/annulus yields a positive gap large enough AND net angular subtraction useful for the finite metric remains open. No numerical parameter scan or catalogue arithmetic. This is the concrete next promising direct occupancy route that avoids K_deg if successful; it does not by itself replace the signed patch descent penalty, so finite record implications still separate. Independent math review required.
