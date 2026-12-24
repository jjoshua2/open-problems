# Finite QMBL density transfer of certified Hubbard and t-J lower bounds

## Result

This original transfer work takes the maximum of our already-proved particle-sector cluster inequalities, now evaluated with the actual conserved particle count of each official finite instance. It introduces a fourth Hubbard inequality optimized at half filling. The package contains **54 useful finite instance certificates of 56 audited metadata rows**: 48 without a deterministic ED reference, six with known deterministic ED references (calibration, not record attempts). One 4×4 Hubbard row at n=1/2 is excluded because the cluster lower bound is weaker than the exact-free-kinetic lower bound. One 50-site Hubbard row is excluded because the official metadata lacks its period vectors, despite plausible tilted-square conventions in the literature. No external leaderboard changes were made.

This expands the finite evidence registry; it does NOT claim 54 new energy records or that all these are QMBL open problems. Existing 8×8 Hubbard and t-J rows are updates/duplicates (not new rows). A lower bound constrains the ground-state energy from below; it does not improve the submitted variational upper bound. The gap in the CSV is the numerical distance to the best listed variational value when available; otherwise the comparator is explicitly projected or stochastic/exact type, which does not automatically form a rigorous upper endpoint.

## Inputs and geometry

inputs.json snapshots all 56 official finite instance data files (source links and exact Git blob SHAs). They are plain square or rectangular nearest-neighbor Hubbard with U/t=8, or square nearest-neighbor t-J with J/t=0.4 and the usual exchange density term. We do not include any t12 added hopping, other coupling, open/cylindrical boundary conditions, infinite-size extrapolation or unsupported lattice. Verify exact parameters/spin counts in transfer.py. Standard rectangular periods are directly determined by the QMBL square/rectangular instance IDs; t-J 18-/26-site tilted periods come from their explicit official cluster metadata. The 56 entries comprise 48 periodic (P) instances and eight periodic/antiperiodic (PA) Hubbard instances. For every period geometry, the verifier constructs Z² modulo the integer periods using the exact adjugate map, checks each nearest-neighbor edge is unique/simple and degree four, and checks each translated cluster has the correct number of distinct sites and bonds. It sums each cluster's rational coefficients over every translation and rotation. Every physical hopping/exchange bond, onsite U, and chemical-potential weight is checked exactly and uniformly. No assumption of a global rotational symmetry is needed: both cluster orientations are all enumerated even on rectangles and tilted tori.

For PA rows, use the conventional antiperiodic y seam (on a square the x convention is equivalent by exchanging axes). Each local open cluster's signed hopping is unitarily gauge-equivalent to the unchanged positive-link cluster: explicitly find a ±1 vertex potential and verify its product reproduces every local bond's sign. Thus each local operator inequality still holds with the appropriate physical link signs. Summing yields the correct twisted global Hamiltonian. This does not equate the P and PA energies, only their rigorous lower bounds.

## Local inequalities and affine transfer

See original certificates in:
- lts_lower/lower.py (Hubbard uniform 2×3);
- qmbl_hubbard_weighted/weighted_2x3.py and weighted_2x4.py;
- qmbl_spin_transfer/tj_lower.py (t-J uniform 2×4);
- qmbl_tj_weighted/weighted_2x4.py and weighted_3x3.py;
- weighted_2x4_half.py (new here).

The prior scripts certify A = K-cI positive semidefinite for every local particle count using exact integer symmetry/Gram/residual checks. Their earlier versions were independently rerun, and the coefficients here are transcribed from those exact original certificates. For Hubbard, K is weighted -t hopping plus local onsite U minus chemical potentials times electron occupations. For t-J, K is weighted projected hopping/exchange minus local chemical potentials times hole occupations. Thus no assumption about local particle number or uniform density is made.

Sum the cluster inequalities over all translations, and both orientations for rectangles. Let m be the number of orientations, W the uniform total bond coverage, μ_sum the exact site chemical-potential coverage per physical site. Then W H - μ_sum N_particles ≥ m N_sites c. Divide by W N_sites:
E/site ≥ (m c + μ_sum ρ)/W.
Here ρ is electrons per site in Hubbard and **holes per site** in t-J. Applying the maximum across all relevant rigorously proven lines is legitimate at each fixed density and geometry. All arithmetic in table transfer is rational. For Hubbard we additionally compute a lower bound on free-fermion kinetic energy with exact rational momentum sums (U>=0) to exclude a weak cluster line; cosine is enclosed by Taylor with factorial remainder, using rational Machin π enclosure and Lipschitz derivative, then the computed lower energy is rounded outward. For t-J use elementary occupancy bond-count bound -4/5 - 12/5 times hole fraction. This conservative screen only excludes a weak line; it does not establish that the retained lines outperform every other published rigorous method.

## New half-filling proof

2×4 weighted clusters, with all integers in units 1/100000: hopping weight classes (outer rung, middle rung, end longitudinal, interior longitudinal) = (12821,177491,74922,159844), U_outer=11726, U_inner=988274; μ_outer=5863, μ_inner=494137, exactly U_i/2 (particle-hole symmetric). c=-2380800/100000. Sum onsite weights is 40, sum hopping weights 10, per-site μ coverage 8(μ_outer+μ_inner) =40, per-bond coverage 10, onsite U coverage 80. All local electron-count sectors (0..16) are certified; the largest unprojected sector dimension 4900 is split by two commuting signed reflections as in the prior weighted 2×4 proof. Each symmetry block is exactly checked by an integer Gram plus strict diagonal-dominance residual, using binary64 for the Gram multiplication solely when exact integer row-square norms prove every dot product partial sum and summand is below 2^53; all int64 operations have overflow guards. Floating optimizer/Cholesky generates factors, never validates the inequality. Integer coverage and positivity re-run passed and returned **-476/625 = -0.7616/site at half filling**, versus earlier weighted 2×4 line -0.822276/site. The official half-filled 16×16 P row has stochastic energy estimate -0.5243359375/site; this is progress in rigorous lower bound, not a proof of the exact value. That new line is included for every applicable density.

## Files and reproduction

- inputs.json: official instance metadata snapshot with source blob SHA.
- transfer.py: standalone standard-library verifier of geometry, link-gauge equivalence, exact affine arithmetic, elementary lower screen, data labeling and CSV creation.
- bounds.csv: all audited rows, including excluded/known ED status, site and total rational bounds, every source affine line, comparator type and point/error, gap, exact-reference fields, source links. The six calibration rows are not new open challenges, but provide additional sanity checks.
- weighted_2x4_half.py: new local exact PSD witness and original numerical optimizer (used for discovery only).
- result_half.txt: all integer positivity margins and exact half-filling result.

Run in this directory:
  OPENBLAS_NUM_THREADS=1 python weighted_2x4_half.py
  python transfer.py

Prior-local scripts listed above must be rerun separately if independently verifying their PSD statements from scratch; transfer.py itself does not claim to reconstruct their certificates. Default table verification has no network dependency.


## Self-contained prior proof copies

The proofs/ directory contains copies of the exact local certificates referenced above; rerun each independently with one BLAS thread. The original uniform Hubbard proof also appears in Left to Solve PR #348697 at commit 5604d8067dea409a11663ff0903c4bcbca444d8a. The earlier weighted Hubbard and t-J originals are pinned in the shared CERTIFIED_LOWER_BOUNDS.md registry. The transferred table and its half-filled witness were independently rerun; table bytes matched.
