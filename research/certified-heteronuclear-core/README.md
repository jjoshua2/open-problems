# Exact continuum spin-count core-occupancy lower bounds: BeH and BH

Two official all-electron, neutral diatomic benchmarks, actual coordinates from QMBL pinned source commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16, unchanged source files and official license bundled. No finite basis transfers.

| Instance | Spin counts | Previous total lower | New total lower |
|---|---|---:|---:|
| Molecule/BeH-R2.50748_q0_s1_none | 3+2 | -26.18584840613428 | -22.671342206668 |
| Molecule/BH-R2.3109_q0_s0_none | 3+3 | -39.99216473533257 | -38.210230029089 |

Exact R=2.507483263863754 and 2.3108969448513754 Bohr respectively, not rounded IDs. Registry physical per-electron values divide by actual electron count (5 and 6 respectively). Source identities and baseline prior exact refs in registry_rows.json and baseline.json. These are not exact ground states, literature record claims, or new variational uppers.

## Exact spectral and spin shell lower

Prolate one-body spectral theorem and form/endpoint domain justification in SPECTRAL_THEOREM.md. Exact rational cells and Legendre finite-tail Schur count prove BeH h0=−8.39905 and rank≤1 below h1=−2.6; BH h0=−12.93288 and rank≤1 below h1=−3.72. One trial of exact Rayleigh below h1 establishes rank exactly one in each. G=h1−h0, core projector P, one-body h≥h1−GP.

In spin sector with n≥1, on wedge^n the operator dΓ(P) is an orthogonal projection Π onto occupied core. Therefore dΓ(h)≥h0+(n−1)h1+G(I−Π). For arbitrary unequal counts n_up,n_dn both ≥1, N=n_up+n_dn, total one-body lower is 2h0+(N−2)h1+G(I−Π_up⊗Π_dn). Nuclear repulsion Z_A/R with Z_A=4 or 5 and Z_B=1. The projection penalty is valid independent of total-spin symmetry beyond fixed spin counts.

For normalized real trial chi, eps=(E_chi−h0)/G≥0 less than one, true low-state squared overlap ≥1−eps. On any wedge^n the norm bound for single orbital occupation difference equals or is bounded by sqrt(eps) as in the two-electron-per-spin proof: decompose by occupation of the two-dimensional span of true and trial orbital; on zero or two occupations both projections coincide, on single occupation the difference is the one-particle projector difference tensored with exterior spectators. Product expansion for two spin sectors gives distance ≤D=2sqrt(eps) outward. Thus replacing true low-space P_occ with trial P_chi costs GD.

## Rigorous positive opposite-spin pair correction

Around heavy nucleus set r_i=distance to A; triangle 1/r_ij≥1/(r_i+r_j), a sum of positive separable features via finite lower Laplace quadrature. For each of three intervals of [0,T], width h, midpoint m, nodes m±bh, b=288675/10^6, weights h/2. Lower by even-power cosh comparison, since (2b)^2≤1/3 and 3^k≥2k+1; discard positive tail. f_k=exp(−t_k r_A)≥0, ≤1; weights total T.

Retain all n_up*n_dn opposite-spin pair interactions via W=sum w_k dΓ_up(f_k)dΓ_dn(f_k), 0≤W≤M I, M=n_up*n_dn*T. Same-spin interactions discarded, not duplicated. In each fully trial-core-occupied sector, compression of dΓ(f) is μI plus positive dΓ of f restricted to valence (orthogonal core), μ=<chi|f|chi>. Off-diagonal terms changing occupation vanish upon compression. The two spin sectors tensor, so P_chi W P_chi≥p P_chi with p=sum w_k μ_k² exact lower. No assumptions on unknown valence orbitals.

For any normalized psi define x=||P_chi psi||, y=||Q psi||. Positivity/compression gives sqrt(p)x≤||sqrt(W)psi||+sqrt(M)y. If sqrt(p)x≥sqrt(M)y, energy of GQ+W is ≥p x²+(G+M)y²−2sqrt(pM)xy, bounded by λ=(p+G+M−sqrt((G+M−p)^2+4pM))/2. Otherwise energy≥G y²>Gp/(M+p)≥λ by evaluating matrix at boundary; trivial if p=0. Also simple Cauchy bound pG/(G+M+p) gives a weaker independent consideration. Full molecular energy lower is 2h0+(N−2)h1+Za/R+max(0,λ−GD); max with zero allowed because unmodified Pauli shell sum plus all positive repulsion is a separate valid lower.

## Independent exact replays

Real rational one-body trial polynomial-exponential in prolate geometry: generator evaluates first-derivative squared kinetic and exact factorial radial/polynomial angular moments. Checker independently integrates second-derivative kinetic, exact source spin, nuclear coordinates, and exact Legendre LDL/Sturm cells. Feature moments use factorial radial factors with exact rational angular exp enclosures from Taylor or stable recurrence, outward intervals, independently checked against saved intervals. Each of six finite cutoffs replayed, selected T=1.5 in both. Exact final outward total lower rounded down at 1e−12; old comparator checked strictly.

Python with SymPy and standard library replays; optional numerical witness generation needs SciPy/NumPy:
    sha256sum -c SHA256SUMS
    python replay.py

Failure retention: failed_N_shadowing.log is an early generation attempt with a variable name collision between particle count N and trial normalization; its spurious values were **not** certificates. Fixed generator reran from scratch, and independent checker derives particle counts from source, preventing this ambiguity. Earlier numerical threshold and weaker parameter screens remain in logs; no approximate-only results selected. All source rows and code are carried separately from prior LiH and Li2 archives.
