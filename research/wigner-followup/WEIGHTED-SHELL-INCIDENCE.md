# Full-shortfall weighted shell incidence: direct soft signed-defect penalty without bad-degree counts

Source-only mathematical follow-up, 2027-01-01. No target or catalogue evaluation, parameter scan, run, phase or finite bound. Depends on the pinned period-lift RIGIDITY setting (Git blob 3d213c83ec7d72744a53bd8e9632aab6e00c03b5 at ba4097d528fdbd5b33915b72d8e44c676bd4b4eb), new primary moderate-scale full directed shortfall lemma [explicit primary shortfall lemma](EXPLICIT-PRIMARY-SHORTFALL.md) SHA7643a8756a77c564de2007f8268bf28c1584a474aa46b9a75642023915ef1d64 (pending independent review when drafted), previous independently approved variable-disk lemma SHA520acd60f3a56bde28aeb4b542a78e4e7a18954ab3d0470987fc18b236dceb8d, and signed-shell patch lemma SHA83386d8b566f4f8d9d2bac888429402016d76e5dfac6d3f7950f7b0669a07224. This result is a genuine unconditional geometric reduction for *any* periodic weights and configurations, given the full-shortfall certificate.

## 1. Weighted incidence inequality, all neighbors through 6a/5

Let s_ij=|x_i-x_j|²/a², with all lifts in the periodic point set counted and only the tagged origin omitted. Let
  S = N^(-1) sum_{i in one period} sum_{j neq origin} (1-s_ij)_+².
Previous primary lemma gives S<=2980D. For radius L<=6a/5, let d_i(L) count all off-origin lifts within L. Let every label carry an arbitrary periodic weight 0<=omega_i<=1; bar omega is its mean. Claim:
  N^(-1) sum_i omega_i d_i(L) <=49 bar omega +392 S.                 (I)

Proof with a square grid, independent of the lattice period: partition the plane into half-open squares of side a/2, n_c points per square c, W_c=sum_{i in c} omega_i. All distinct points in one square have squared separation s<=1/2, so each ordered internal pair contributes at least 1/4 to S. Hence the mean internal ordered-pair count is at most 4S. If two cells contain points at distance<=L<=6a/5, their two integer grid indices differ by at most 3 in each coordinate: index gap>=4 forces coordinate separation>=3a/2>L. Denote the index-neighborhood by C(c), cardinality at most49 including c. Therefore
  sum_{i in c} omega_i d_i(L)
     <= W_c sum_{d in C(c)} n_d
     <=49 W_c + sum_{d in C(c)} W_c (n_d-1)_+.

For nonnegative integers x,y, x(y-1)_+ <= x(x-1)+y(y-1). If x<=y then x(y-1)_+<=y(y-1) when y>=1, while y=0 gives zero; if x>y then x(y-1)_+<=x(x-1). Thus W_c<=n_c yields
  W_c(n_d-1)_+ <=n_c(n_c-1)+n_d(n_d-1).
Summing over cells gives at most 98 times the sum of internal ordered-pair counts, since grid adjacency is symmetric and maximum neighborhood size49. Combining gives (I).

The limiting mean is rigorous even for an arbitrary oblique period cell incommensurate with the square grid. Sum over finite unions of grid cells in growing centered square boxes, also adding their at-most-three-cell boundary neighborhood when upper bounding the right side. Each pair of points in the same grid cell appears in the directed shortfall sum for one box enlarged by O(a). Fix the configuration. It has finitely many labels and locally finite periodic lift, so counts/weights/finite-range neighbor sums are uniformly bounded for this fixed configuration, and boundary contributions are O(box side) versus area O(box side²). Periodicity gives the same density-one normalization and per-label average for the directed sum, weighted incidence and bar omega in the limit. No bound on this fixed-configuration boundary constant is used in (I), and the resulting inequality is uniform in N, spacing, cell shape and clusters. Own nonzero periodic images included. No assumption of degree bounded by Euclidean packing of the original points.

This estimate improves the finite-range upper incidence step of the variable-disk lemma: it needs no Gaussian localization at an extra scale, no square-root subset penalty, no hard exceptional set, and no enormous K_deg. If omega=1_F for any hard set F, it gives weighted incidence<=49 p_F+392S, but it does not itself improve p_F's hard graph-ball regularity estimates. Its distinctive application is to actual soft radial loss.

## 2. Signed form loses only soft weighted incidence

Choose any shell edges E within r<=L<=6a/5 and with r>=r_->0. All translation-orbit incidences are counted. Let H_e=r^-3(3u_e u_e^T-I), P_e=2r^-3 u_e u_e^T, b_i periodic displacement, |b_i|<=B. Let
  Q_H = N^-1 sum_{e unordered} (b_i-b_j)^T H_e (b_i-b_j),
  Q_H,w = N^-1 sum_{e unordered} w_i w_j (b_i-b_j)^T H_e (b_i-b_j),
with w_i=1-omega_i and pmax=r_-^-3. The remainder coefficient 1-w_iw_j is nonnegative and <=omega_i+omega_j. Because H_e<=P_e and each positive form <=8pmax B²,
  Q_H <= Q_H,w +8pmax B² N^-1 sum_{e unordered}(omega_i+omega_j)
      <= Q_H,w+8pmax B² [49 bar omega+392 S].                      (II)
Use actual translation-orbit pair multiplicities: each unordered nonself edge contributes once to each endpoint, so the weighted edge sum equals the directed weighted incidence for the shell; own-image edges are harmless since b_i-b_j=0. This is an upper bound on the discarded signed contribution only; the sign of Q_H,w stays intact.

Use soft disk weights w_i=min(1,s_min,i/sigma²) for fixed 0<sigma<1 and the proven pointwise area-loss estimate omega_i <= (1-s_min,i)_+²/[4 sigma²(1-sigma²)]. Since nearest-neighbor shortfall is part of S,
  Q_H <= Q_H,w +8pmax B² *2980*[392+49/(4sigma²(1-sigma²))] D.     (III)
No K_epsilon, K_deg, reverse graph-ball propagation count, or small-angle tolerance enters this particular discarded-edge cost. The dependence on sigma is inverse first power in the radial slack, as in the variable disk lemma. The coefficient remains large but finite/moderate compared with the previous massive exponential count. The broader objective is to retain rather than pay by worst amplitude all these weighted edge contributions.

Pointwise (II) is also usable with any nonnegative symmetric edge attenuations k_e<=1 whose residual <=omega_i+omega_j, even if the attenuations depend on the configuration. It is a purely algebraic quadratic-form bound for the original smooth displacement field. Thus it does not differentiate a discontinuous graph indicator, a minimum separation, or the weights. In a force descent/integration-by-parts argument one can use it as a pointwise second-derivative estimate on the already fixed smooth field, then integrate over configurations. It does not assert that modifying the test field itself by w_i preserves divergence; if that is proposed later the needed weight derivatives and coordinate singularities must be handled explicitly.

## 3. Remaining signed compatibility bottleneck

The retained weighted signed form Q_H,w is not automatically bounded by the sharp ideal triangular-lattice value. Variable disks and shortfall charge control discarded radial area, and (I) controls clustered multiplicity, but they do not force six globally consistent neighbor directions in the retained soft graph. A square-like fourfold star, or a locally missing shell (all remaining pair radii >=a), can have zero radial shortfall in its neighborhood and yet lack a triangular patch. Global universal optimality rules out an entire nontriangular density-one configuration with D=0; a local zero shortfall is not equivalent to local triangular order. Therefore any argument assigning ideal signed cancellations solely from the local scalar weights is unsupported. Pairwise H<=P remains valid but loses the intended cancellation. The required next input is a quantitative *two-sided* occupation/angle or local triangle compatibility control, preferably directly weighted and without graph-ball hard tags. Existing two-scale occupancy and soft-arc angular lemmas offer ingredients but no full signed compatibility estimate.

The primary right-cell ExceptionalComparison.lean contains strict Bernstein margins in its proof of exceptional_adjusted_nonneg; these may give a fixed two-sided radial deviation charge in a separate source review. This note deliberately does not assert a right-cell constant or reroute into constant-tuning. The new exact transport inequality (I)-(III) addresses the actual weighted incidence bottleneck, independently of any future right-cell estimate. No finite coefficient improvement or numerical energy claim follows until a signed retained-graph estimate is independently established.
