# Finite SC/Gamma HEG3D positive solid-ball mixture certificates

Attribution: base multimode CAR theorem and radial integer witness from detochenko LTS PR #350635, head 25323ffd66b9aefa717bfda79d675f2e8bcf51a5, public source `run.py` Git blob eae4ab38d862169ef9a723062548efc23ad46963. It credits our overlapping-orbital insight #352629. New positive solid-ball mixture and signed Fourier coefficient were first strictly verified for thermodynamic rs=1 in `../ballmix_rigorous/`, now submitted in #352629. This archive transfers the actual finite theorem, not the continuum scalar bound. No external writes or claims of leaderboard acceptance. Official metadata pinned to `quantum-many-body-leaderboard/quantum-many-body-leaderboard` commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16, exact per-instance metadata blob SHAs in registry.json. Prior strongest exact records are merged from preceding original Gaussian ledger, `../../lts_ueg_new_overlap/finite/registry.json` and `../frozen/registry.json` (copies before publication, latest exact floors). The finite Fock-space operator identity and exact Pauli filling were derived and independently audited in these earlier archives.

## Finite Ewald identity and exact compact-smearing constant

All energies in Hartree/electron, N fixed and cell cubic SC side L=(4πN/3)^{1/3}rs. Let G have zero spatial mean and Fourier 4π/q² for q≠0; ξ=lim_{r→0}(G(r)−1/|r|). The QMBL periodic Coulomb Hamiltonian is ∑_{i<j}G(x_i−x_j)+Nξ/2. Let η be a positive radial probability measure in R³, X,Y independent η, φ(x)=E[1/|x+X−Y|]. Newton shell averaging gives φ(r)=E[1/max(r,|X−Y|)]. So W=1/r−φ≥0, W vanishes beyond twice largest radius, φ(0)=A=E[1/|X−Y|], and ∫W=(4π/3)E|X|²≡W0. Fourier `v1(q)=4π ηhat(q)^2/q²` is nonnegative. The periodic smeared Green function Gη has zero mean and Fourier v1(q), absolutely summable (solid-ball transform decays as q^-2). Periodizing W and subtracting its mean gives G=Gη+Wper−W0/V by equal nonzero Fourier coefficients. At origin, ξ=Gη(0)−A+∑_{n≠0}W(nL)−W0/V. Combining pair and original self explicitly yields

Epot = (1/(2V)) Σ_{q≠0}v1(q) b_q† b_q − (N/2)A − (N²/(2V))W0 + ∑_{i<j} Wper(x_i−x_j) + (N/2)∑_{n≠0}W(nL).

Both omitted terms are nonnegative. This identity includes all self/background and image terms, with correct N² zero mode rather than N(N−1). No infinite-volume approximation, no reciprocal self-tail truncation, and no assumption that the smearing support fits inside the box are needed. At rs=1, dividing by N gives exact constant −A/2−E|X|²/2=−Cself−Cback. Scale all charge radii by rational λ and physical density rs: constant exactly (−Cself/λ−λ² Cback)/rs. The charge pair moment for uniform solid balls radii r,s (u=max(r,s), v=min(r,s)) is A_rs=3/(2u)−3v²/(10u³), and moment E|X|²=3r²/5. Thus both constants computed by rational sums of positive normalized 32-component mixture. Rational witness explicitly included; no optimizer requirement or numerical reciprocal tail.

## Signed finite density-wave coefficient

The same finite operator estimate remains valid for w(q)=sqrt(8πβ(1−β))ηhat(q)/|q|, which can be negative. Strengthen its triangle step to |M_q|≤X_q(√(α_q+B_q)+√α_q), then w M_q≤|w||M_q| and the original Young estimate is unchanged since w²=2v1 β(1−β). q=0 omitted. The κ and quadratic term are unchanged. On each actual reciprocal transfer q we evaluate signed ηhat(q)=Σ_j w_j 3(sin(qr_j)−qr_j cos(qr_j))/(qr_j)^3, using exact rational π bracket and interval Taylor. Small qr≤1.1 uses entire alternating series with first omitted term, larger qr uses certified quadrant reduction |y|<1, Taylor to degree25/24 and uniform Lagrange remainder, no libm sin/cos. At large λ even when q r>25, argument reduction checks explicitly every actual evaluation; this is not an approximation dependent on tested intervals. The previous 205-rational-control audit of transform and derivative is preserved in `../ballmix_rigorous/`. This discrete transfer requires no quadrature or derivative/curvature bound. In particular we do not use the continuum interpolation of the positive-part occupation integral.

All finite compact κ supports are classified by outward exact rational π/root bounds on integer squared reciprocal radii; actual SC orbit multiplicities, q=0 and beta=0 exclusion, signed interval products and exact Pauli filling as previous finite transfer. Each finite mode f normalized separately with exact rational scales, strict norm<1 verified. Actual finite orbit degeneracies counted, no omitted lower one-body eigenvalues outside compact witness support since outside kinetic floor exceeds every filled lower-endpoint eigenvalue. Density scaling: T/rs², all interaction and CAR correction terms /rs, b rational for g/h only, charge radii λrs. A result below strongest prior is retained as negative control, not published as improved certificate.

## Reproduction

`OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python multi_ball.py` runs initial strict interval screening. `python make_table.py screen.log refine.log` selects only strict gains over exact prior floors. `python replay.py` re-evaluates selected λ,b, mode scales without optimizing. `python audit_norm_geometry.py N` independently reconstructs exact geometry, spin fill and row norm using rational arithmetic and two combinatorial multiplicity counts. Metadata, prior ledger, rational witness, signed interval source and logs saved together. No GPU or workstation use.

### Later sweep (not launched here)

The same pinned metadata plus prior ledger has 18 additional equal-spin SC/Gamma rows on N38 (3), N66 (5), N114 (6), N162 (4). Start in an independent copy of this archive (do not overwrite the frozen 37-row ledger). A bounded first pass is:

```sh
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python multi_ball.py \
 '38:19:1:0.9,0.925,1,1.3,1.35,1.6,1.8,1.9,2,2.1,2.3,2.4' \
 '66:33:1:0.9,0.925,1,1.3,1.35,1.6,1.8,1.9,2,2.1,2.3,2.4' \
 '114:57:1:0.9,0.925,1,1.3,1.35,1.6,1.8,1.9,2,2.1,2.3,2.4' \
 '162:81:1:0.9,0.925,1,1.3,1.35,1.6,1.8,1.9,2,2.1,2.3,2.4' > screen.log
python make_table.py screen.log
python replay.py > replay.log
```

First smaller sizes then bigger; stop on time budget, preserve negative controls. Reconfirm source ledger latest prior before any new accepted claim and run independent `audit_norm_geometry.py` for each winning N. This does not presume the charge scales generalize to polarized/unequal spins, and does not assert a continuum extrapolation from finite N.

## Completed strict evidence (2026-12-24)

Initial screen and rational local-scale refinement both exited 0. Tested 37 actual official SC/Gamma equal-spin benchmark instances, selected 34 strict improvements: 22/23 N14, 9/10 N54, 3/4 N246. The three exclusions are N14 rs3, N54 rs3, N246 rs1, with strongest prior retained. All 34 selected rational scales and b values were independently replayed without optimizing (exit 0). Exact independent Fraction geometry, q-cell membership and CAR norm audits for all three N also exited 0: (grid, orbit reps, radii, active q radii) = (6859,218,117,159), (26193,722,287,392), (119825,2963,782,1078). Separate ball transform audit extended to x=80: 165 individual rational controls and 35 rational mixtures passed, including nine strictly negative transforms.

Representative improvements: N14 rs=.1 105.981053→106.016600 Ha/e (gain .035547); N14 rs2 +.013591; N54 rs2 +.013100; N246 rs5 −.114645→−.111246 (+.003399), rs10 −.071369→−.071062 (+.000307), rs20 −.040338→−.039991 (+.000347). All exact fractions, official IDs, prior values, metadata SHA and exclusions in registry.json; table in TABLE.md. N246 shared traversals took 136.3s initial, 160.0s refinement and 127.1s selected replay. Entire lane elapsed approximately 11 minutes including scripts, other sizes and independent audits, capped at two CPU threads. No GPUs or workstation. Neither acceptance nor independent external review is claimed.
