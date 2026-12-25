# Direct U4 square Hubbard TDL lower improvement: four-site opposite-edge scalar gauges

Freeze separately from prior U6 gauge packet, independent audit subsequently passed; see AUDIT.md and audit archive. Actual QMBL spinful square nn Hubbard H=K+U D, t=1, unshifted D=sum n_up n_down, fixed total density n, physical energy per site. Direct optimization at U4, not coupling inference from U6. Source current and pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16 matched exactly for all seven included raw JSONs. Before registry d6e90aa1e0d9e6f8704e188b0372a818a53e7046 and latest dcc14445594e465e47c6fbfa59576bd31de89cfe preserved. Prior U6 scalar gauge proof blob3976f7029b51c126841a610598126b59290dbf92 SHA3bbf21bd3fe5a2f9b5815874f9b75395ffa056816ceddedc4d44bc919e098fcd independently PASS receipt085880df32e715c8256aa6e6c14cb703806a9c7a; copied exact certification metadata and inherited code only. First direct U4 optimization considered all .5,.6,.75,.8,.875 and also final .3 check; alternate 4-site gauges focused .5,.6,.75 objective with all high densities recomputed. Only strict wins should be carried to registry after independent audit.

| actual row | strongest exact comparator | new lower | gain | current upper | nominal center |
|---|---:|---:|---:|---:|---:|
| U4 n=.5 | −1.284844294 | **−1.278587946** | .006256348 | −1.1044 | −1.141 |
| U4 n=.6 | −1.385448044 | **−1.348269309** | .037178735 | −1.13134 | −1.1845 |
| U8 n=.5 | −1.281508431 | **−1.278587946** | .002920485 | −.97428409 | −1.066 |

Two direct U4 rows; third monotonic coupling inference only, not direct U8 optimization. U4 n=.6 closes ~14.6% of previous rigorous interval width (.254108044), n=.5 ~3.5%. Still no exact ground-state or phase/order claim, no numeric literature record. Other actual U4 densities n=.3,.75,.8,.875 fail to improve; in particular this candidate is weaker than new U6→U4 concavity floors at all three high densities. Preserve those, no replacement. All exact nonwins retained in certified_U4_plaquette.json.

## Inherited and new operator definitions
The 28 lower operator terms are exactly those in earlier U6 packet: physical center/perimeter hopping, corner/edge-center/center onsite and chemical weights, translation-zero two-site density, SU2 spin exchange, further-neighbor and pair hopping, SU2 scalar bond-density-assisted hopping, doublon-charge and doublon-doublon gauges. Source gauges.py, prior_cluster.py, prior_gauge_joint.py copied from frozen proof. Physical coefficients obey 4p0+8p1=12q α, 4p2+4p3+p4=6q U, μ=(4p5+4p6+p7)/(6q), q=200000, α=6067/12500, μ=-8167/80000.

New genuine 4-site gauge placement: on each of four open 2x2 plaquettes inside 3x3, take each of its four edges as active unordered edge e=(i,j), opposite parallel disjoint edge e'=(k,l). g=+1 if active edge contains center site4, else -1. Define two additional p terms (indices28,29) with operators
  sum_(e,e') g K_ij (n_k+n_l−2),
  sum_(e,e') g K_ij (D_k+D_l).
Here K_ij=-∑σ(c_iσ†c_jσ+h.c.). Each pair has four distinct sites, opposite density/doublons commute with active hopping, so Hermitian and SU2 invariant. All translated placements of a fixed physical **ordered active/opposite edge pair** have zero total weight: among four local plaquette positions two active edges center-incident and two perimeter for each oriented relative position (exact 5×5, 5×7, 8×10 translated dictionary checks in certify.py). Thus all extra terms cancel exactly under translated average; no added physical interaction. Spatial rotation/reflection maps placement to placement preserving g and active/opposite role, so D4 invariant. Final q-scaled coefficients p28=139 and p29=57797 (dominant doublon-assisted hopping); both nonzero. Joint optimized improvement is not attributed solely to new terms without ablation.

New terms constructed by vectorized exact prefix-CAR matrix; independent check_plaquette.py uses literal full 18-mode sequential annihilate/create prefix parity, separate square list, both terms for every column in all19 charge sectors, exactly matching sparse matrices, all pass. No projection of actual state to a single spin sector: local scalar Hamiltonian SU2 symmetry implies that every local total-spin multiplet represented in minimal nonnegative Sz for fixed N. Old terms inherited separately audited. Exact spatial and spin signed permutation projections verified commute and complete with rank/multiplicity, all125 nonempty projected blocks. Fixed-density local number fluctuations fully accounted.

## Exact certificate and TDL transfer
All 30 local sparse integer terms are Hermitian, all physical coefficients exact. Sum translated H_loc(p)/(6q) = α K+U D−μ N. Gauge dictionaries prove separately zero physical weights for three inherited pair displacement classes and two new plaquette operators. As above for periodic tori; boundary seam only bounded electron operators, O(side) corrections vanish per site. Exact CAR all19 sector matrices; numeric proposal eigenvalues untrusted, integer candidate cuts floor(q e_N)-2500. For each signed symmetry projected block use Cholesky FP solely as rounded integer Gram proposal R; explicit finite/max-abs raw guard, cast int64, each row squared norm <2^53 exact bounded chunks and Cauchy ensures ordinary CPU binary64 Gram exact integer. Check integer residual Z=A S²-RR^T symmetric strictly row diagonally dominant and all relevant overflow gates. This proves projected blocks PSD, no approximate eigensolver energies trusted. All125 blocks PASS, minimum exact residual 16235310972. Script explicitly refuses -O. Exact all block dimensions, cut integers, scales, residual margins in certified_U4_plaquette.json.

For average translated local charge probabilities at fixed total density, mean9n, exact LP lower convex hull over all19 local sector cuts: enumerate every pair bracketing mean. n=.5 active hull4–5; n=.6 active5–6. Physical e(n)≥hull(cuts/q,9n)/6+μ n+(1−α) K_min(n), exact residual kinetic anchor prior Legendre lower at actual free band ε=-2(cos kx+cos ky), verified fresh exact floor_K directed trigonometric and midpoint integration at all six density points. No finite extrapolation of interacting energy. Coupling transfer U8 at n=.5: H8-H4=4 D≥0 at identical physical geometry/density, hence e8≥e4≥the direct exact lower. monotone_transfer.py exact fraction and current comparator. Independent U6→U4 older concavity transfer is distinct, not weakened by direct high-density nonwins.

## Proposal screens and nonwins
opt.py used frozen U6 gauge vector scaled to U4 as seed, up to40 SLSQP iterations with weighted objective across .5,.6,.75,.8,.875 and exact physical coefficient constraints; sparse numerical eigsh on candidate sectors2..10 then all19 sectors. Its all-sector numerical proposal improved only .6 vs strongest pending/U6 comparator (approx −1.365249), .5 ~−1.30366 no, .75 ~−1.361311 lost to U6 transfer −1.359892 (even before proof reserve), .8/.875 no. No exact spectrum certificate spent on this dominated proposal.
opt_plaquette.py added two opposite-edge four-site terms and focused lower densities with weights .38/.42/.20 for .5/.6/.75, still computed all high-density comparison rows (zero objective weights .8,.875). Max35 iterations, reached limit, not certified optimizer convergence. Final p froze from best observed result, snap q integer preserving physical sums and recompute all charge spectra. Exact certificate demonstrates strict .5,.6; .3,.75,.8,.875 nonwins. Distinct four-site operator proof and focus improve lower-density bounds, not evidence that any one coefficient is wholly responsible or that numerical optimum attained. All numeric logs and base nonwin retained. No brute-force larger system and no unrelated further retuning.

## Exact provenance
Official source blobs pin/current equal:
 U4 n=.3 cfd832d89c66ba7d3f77b66a27d2bd8922009f1d
 U4 n=.5 491ac34355ba301523396fa3514533a01f7185ed
 U4 n=.6 5e52bd3a72ba9b2023f6beb6f12c849c5f8d058c
 U4 n=.75 e3ca36d9f87a49e2493ceccbd6783b397a72a161
 U4 n=.8 faa41160a30145919989238cec8f9f2e5945dc1e
 U4 n=.875 332c4f19df08bfc6a866985df1bf4f0dc6e5518f
 U8 n=.5 b71e96d2afd7e5557c8a97c165188601cedd3c59
Apache-2 source license included. Nominal benchmark literature (LeBlanc/Qin et al) raw metadata, not certified comparator. Prior U6 transfer raw proof blob3976..., independent receipt085880d... preserved separately. Credit earlier user prior shared 3x3 weighted sector hull, CAR signs, residual proof and free-band lower from research/certified-hubbard-square-tdl-highdoped and prior original doped floor. Original method contribution here two genuinely four-site zero-sum gauge operators within local sector certificate, not general priority claim.

Reproduce from extracted directory:
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B check_plaquette.py
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B certify.py (all125, six density comparisons and exact free-band anchors)
 python -B -O monotone_transfer.py (simple rational coupling transfer after exact proof)
Expected frozen logs. No public edits, no ground-state or phase claim. 
