# Smaller direct Hubbard ext36+PH lower certificates

Three approved actual QMBL periodic nearest-neighbor square Hubbard cases (raw unshifted H=T+UΣn_up n_down, t=1). Fixed balanced half filling: L4 U2 = 8+8, L6 U8/U6 =18+18. All three have no deterministic exact ED entry in current official metadata; listed exact references are stochastic sign-free AFQMC. Each direct floor independently exact verified and compared with prior research-index lower; source metadata and registry head checks preserved. No variational record or ground-state numerical exactness claimed.

Results:
- Hubbard/square_16_P_8_2: exact lower −141731/125000 = −1.133848/site, prior −594419/500000 = −1.188838. Gain +.054990, closes ~88.2% of previous gap to AFQMC center −1.1265. Raw −32126653005582043972931/28334198897217871282176.
- Hubbard/square_36_P_18_8: exact lower −279747/500000 = −.559494/site, prior −140531/250000 = −.562124. Gain +.002630, closes ~7.7% of gap to AFQMC −.52777778. Raw −224408766092724450853526897851/401092572728463209067316248576.
- Hubbard/square_36_P_18_6: exact lower −691217/1000000 = −.691217/site, prior −693513/1000000 = −.693513. Gain +.002296, closes ~6.7% of gap to AFQMC −.65944444. Raw −69310488131888142856048102825/100273143182115802266829062144.

## Attribution/proof
Baseline framework (PQG/local moments, spin algebra and equations of motion, numerical ADMM) from detochenko public LeftToSolve PR #346726, pinned head 233385b42ab8b2674d3e3724f8315071903efe11, source blob ca1b7e106f633520c9e577363dd4fabe32c18a07, Apache-2.0. Original archive jjoshua2/open-problems 89ad69fad3462bfe15ac692e0f2b94c0c22416e0 research/certified-hubbard-external-346726. Our original ext36 adds 8 ordered axial nearest/second-neighbor pairs to previous ext28, and PH exact relations at half filling. Operators define O†O and OO† PSD matrices on each momentum. L4 uses radius2 displacement set and periodic modulo geometry; all pair/triple labels explicitly verified unique. L6 uses radius5 set. Both use exact same proof framework, finite-specific operator enumeration and exact equality constraints, not assuming numerical bound transfers across sizes.

At half filling full PH both spins preserves H since H→H+U(V−N), N=V. Average symmetry partner; exact integer momentum relations appended (49 for L4,197 for L6), validated independently on closed-shell Slater/PH symmetry mixtures by phcheck.py. Exact integer/radical evaluator rebuilds all terms, includes dyadic Gram-factor PSD corrections and residual bounds. L4 phase exact integer values; L6 phases rational plus √3/2 with exact integer square-root bracket. The numerical ADMM solves approximate candidates only; exact proof does not depend on convergence, eigenvector accuracy or comparator energy. Prior ext36 witness structures reused, not previous numeric lower results.

## Numerical path, controls, resources
Each case 2000 updates, selected best candidate using floating proposal evaluation before exact checker. L4 U2 cold ordinary ADMM (no same-U previous direct witness). Candidate improved from −1.135445 at 500 to −1.133847 at 2000; solve 30.61s, max RSS117532 KiB, exact check 6.37s. L6 U8 old same-sector ext12 dual padded for new operators, zero primal warm. Warm0 proposal −.562149 weaker than previous exact; 500-step −.573493 worse, then 1000/1500/2000 −.560234/−.559667/−.559493. Solve154.52s, peak512832 KiB, exact41.49s. L6 U6 old same-sector U6 ext12 dual plus actual U8 ext36_ph primal state; warm0 −.693537 weaker, then 500/1000/1500/2000 −.691780/−.691377/−.691274/−.691217. Solve152.80s, peak512868 KiB. Negative initialization/undercooked stages retained. New structure plus optimization changes may both contribute; no claim of exact relaxation optimum or isolated structural gain. All source/logs/witnesses frozen. No public actions.

## Reproduce
From folder, with attributed original run.py in ../lts_hubbard_comp346726/, saved-state exact certification (no optimization), e.g.:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python exact_finite.py 4 2 8 ext36_ph L4_U2_2000.npz replay.json
    cmp replay.json L4_U2_exact.json
For L6 U8/U6 arguments 6 8 18 or 6 6 18, witness L6_U8_2000.npz or L6_U6_2000.npz. Each independently regenerated exact JSON; no prior bounds assumed. Numerical regeneration:
    bash run_case.sh 4 2
    bash run_case.sh 6 8
    bash run_case.sh 6 6
One BLAS CPU, prior same-sector ext12 witnesses in ../lts_hubbard_finite_broad/L6_U{8,6}_nf18.npz for warm proposal only; second uses newly saved U8 numerical primal state. Live registry head checked before each original launch (registry_checks.txt). Fixed metadata blob SHA in official_metadata.json and bounds.csv. Source proof method not altered except finite L/U/N inputs and ext36+PH operator selection.

## Separate ED consideration
Existing archive qmbl_hubbard_cert/ed_momentum.cpp + ed_momentum.py and ED_METHOD.md validates a symmetry-reduced numerical ED solver for 4×4 periodic x / antiperiodic y (PA), including independent Fock action and free closed-shell tests. It is **not** validated as P/P 4×4 U2. PA proof uses unique noninteracting closed shell and continuity for U>0 to establish ground translation sector; periodic 4×4 free shell is degenerate. P/P adaptation requires removing AP seam signs, independently rechecking compressed Fock action and proving correct translation sector (or searching all sectors). Thus no practical *already validated* P ED result from that archive. The direct rigorous lower here does not rely on this unvalidated adaptation. No ED run launched.
