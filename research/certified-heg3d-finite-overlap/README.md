# Certified finite cubic Gamma 3D electron-gas lower bounds

These are lower bounds for the *full finite-cell* Hamiltonian, not variational upper energies, projected estimates, finite-basis eigenvalues or thermodynamic extrapolations. QMBL currently has no lower-bound class; preserve in research registry rather than asserting admission as a leaderboard score.

The source instances and Hamiltonian are pinned to quantum-many-body-leaderboard/quantum-many-body-leaderboard commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16, RULES.md §12.1–12.2, and exact blob hashes in metadata.json. All included instances are cubic sc, periodic boundary P, Gamma twist, N/2 particles of each spin. The official storage convention is **total Hartree**, displayed divided by N; our lower_rational is Hartree/electron and the corresponding total is N times that exact rational. The Hamiltonian is
H = T + sum_{i<j} v_E(r_i-r_j) + N xi_L/2,
where v_E is the q=0-excluded Ewald Coulomb interaction and xi_L is the cubic Madelung self-term.

## Exact operator theorem in finite volume

This is a finite-cell extension of the lower theorem in the provisional LeftToSolve PR #350635 (detochenko/open-math-agents@7ec35f0f368f8507b4e8ffbd9bb83cefe14404fd) with the overlap-aware CAR strengthening of #352629. Unlike the original thermodynamic statement we need no Riemann-sum convergence or infinite-volume approximation. The base theorem's finite algebra can be derived as follows.

Let L=(4*pi*N/3)^(1/3) r_s, V=L³, and reciprocal momentum grid k=(2*pi/L)m, m in Z³. Split 1/r into v_1=erf(r/a)/r and v_2=erfc(r/a)/r. In the finite box
v_1(q)=4*pi exp(-a² q²/4)/q² (q nonzero),
and the periodized short-range part with background is at least -pi*a²/V since v_2 is nonnegative and its spatial integral is pi*a². With b_q the density wave, the exact finite operator lower bound is
H >= T + (1/(2V))*sum_{q != 0} v_1(q) b_q† b_q + N C,
C = -(1/(2V))*sum_{q != 0} v_1(q) - (N-1)*pi*a²/(2V) + xi_L/2.
In particular we retain the exact N−1 factor and the finite Madelung self-energy. No continuum self-energy is substituted.

For radial compactly supported f_i,g_i,h_i,e_i from witness_rational.json.gz, f_i,h_i live below their own threshold and g_i,e_i above. Define the ORIENTED kernel K(s,t)=sum_i[f_i(s)g_i(t)+h_i(s)e_i(t)], and A_q=sum_{k,sigma} K(|k|,|k+q|) a†_{k+q,sigma} a_{k,sigma}. The CAR commutators [b_q†,A_q] and [A_q†,A_q] are sums of K and K², respectively, times n_{k,sigma}−n_{k+q,sigma}. Let M_q,B_q their expectations and alpha_q=||A_q† psi||². For beta(q) in [0,1), Young's inequality and Cauchy–Schwarz give
(1/2) v_1(q) ||b_q psi||² >= w(q) M_q − beta(q) B_q − alpha_q,
where w(q)=sqrt(8*pi*beta(q)*(1-beta(q))) exp(-a²q²/8)/|q|. This follows by bounding M_q by ||b_q psi||[sqrt(alpha_q+B_q)+sqrt(alpha_q)] and applying weighted Cauchy to the bracket. At beta=0 the inequality is immediate.

By Parseval, the sum of alpha_q/V is the spatial norm square of the CAR operator row Z=sum_{i,sigma}(F_i† G_i−E_i H_i†), with F_i(x)=V^(-1/2) sum_k f_i(|k|) exp(ik*x) a_k (and analogous G,H,E). The minus sign is valid because h_i and e_i have disjoint supports. The operator-row Cauchy bound is its squared row norm times sum_i,sigma(||G_i psi||²+||H_i† psi||²). For one spin let A_i=||f_i||²_L, B_j=||e_j||²_L, C_ij=<f_i,e_j>_L, all using V^-1 sum over actual finite k. The paired CAR bound from #352629 follows directly from the spectral norm of F_i†F_i+E_j E_j†: this operator is B_j I + dGamma(|f_i><f_i|−|e_j><e_j|), with positive one-body eigenvalue at most A_i−|C_ij|²/(A_i+B_j). (The exact norm is (A_i+B_j+sqrt((A_i+B_j)²−4|C_ij|²))/2.) The triangle bound for disjoint pairs (50,29) and (49,28), zero-based, and remaining unpaired components gives sufficient norm condition
2[sum_i(A_i+B_i)−sum_pairs |C_ij|²/(A_i+B_j)] <=1.
The certificate chooses a rational common scale for f,e and asserts the *outward upper bound* on this expression is strictly below 1 at every finite N. The choice of rational scale need not itself be proved optimal.

Summing the density-wave inequality, using the row estimate and retaining the full reciprocal-grid commutators yields
E/N >= (2/N) sum_{N/2 smallest k} Lambda(k) − (2/N)sum_k C_h(k) + C,
C_g(k)=sum_i g_i(|k|)², C_h(k)=sum_i h_i(|k|)²,
Lambda(k)=k²/2 − C_g(k)+C_h(k) +
  (1/V)sum_{p != k}[ w(p−k)(K(|k|,|p|)−K(|p|,|k|))
      − beta(p−k)(K(|k|,|p|)²−K(|p|,|k|)²)].
Indeed each momentum occupation is between zero and one, and each spin has fixed N/2, so the sum of the N/2 lowest scalar costs is an exact lower bound without assuming the physical state is a determinant. The q=0 term is excluded everywhere. Alpha_0 may be included in the nonnegative Parseval upper bound harmlessly. Where all radial functions vanish, Lambda(k)=k²/2 exactly; when outside the support the code proves the lower endpoints of the N/2 selected scalar costs lie below the lower bound on the outside kinetic cost. Hence the full infinite plane-wave space is covered; there is no finite basis truncation in the lower claim.

## Density transfer

At r_s=1 compute the dimensionless grid and all coefficients once. For arbitrary r=r_s use f_r(k)=r^(3/2) f_1(r k), e similarly; g_r(k)=b*r^(-1/2) g_1(r k), h similarly. Let a_r=r a_1 and beta_r(q)=beta_1(r q). The paired CAR norm is unchanged exactly, because the grid volume scales as r³. The kernel scales as b*r and w scales as r, so the linear commutator term scales as b/r; the remaining quadratic terms, including C_g,C_h and the beta term, scale as b²/r. The Ewald constant C scales exactly as 1/r. Thus Lambda_r = T_1/r² + b B_1/r + b² D_1/r and the global C_h cost is b²/r times its r=1 per-electron value. This relation permits reuse of *the same rigorous finite grid*, no extrapolation or numerical matching between different N. The rational b grid 0,1/40,...,2 is screened by its certified lower endpoints; the largest valid endpoint can be used. Selecting the maximum of multiple exact lower certificates incurs no statistical multiple-testing correction.

## Independent numerical enclosure

The rational witness stores integer radial endpoint data and integer beta values; no floating-point optimizer is needed to define it. The momentum grid is enumerated exactly as integer triples. Every radial-shell and beta-shell lookup is verified to lie strictly within the indicated interval, except exact zero; the reciprocal cube is proved to contain the entire compact support. The cubic box signed-permutation multiplicities are obtained from exact enumeration; all orbit reps have identical scalar costs by radial symmetry. The interval implementation uses ordinary IEEE binary64 basic operations and outward nextafter endpoints, conservative gamma error for NumPy sums/matrix products, extra absolute padding for subnormal errors, and an alternating Taylor series with range reduction for exp(-x) (no libm exp). Pi is bounded by exact Machin alternating rational sums; box L and the Madelung contribution use separate exact rational interval arithmetic. All reciprocal sum coefficients are bounded, including the Gaussian tail.

For Gaussian reciprocal sum, enumerate integer cube [-J,J]^3. Integer multiplicities of squared norm are computed by convolution of exact one-dimensional counts, and the total count is checked to be (2J+1)^3. For c=a²(2*pi/L)²/4, full 1D sum is at most S=1+2 exp(-c)/(1−exp(-3c)). The union bound on the 3D Gaussian weight outside the cube is 6 exp(-c(J+1)²)/(1−exp(-c(2J+3)))*S². On that tail, divide by (2*pi/L)²(J+1)² to bound 1/q² and multiply by the exact prefactor. This retains the omitted reciprocal tail on the safe side. The cubic Ewald constant at unit length is enclosed by the two exact sums at Ewald parameter sqrt(pi), minus 3; each of the erfc and reciprocal terms is enclosed using rational Taylor series and their outer tail via Mills' inequality and the same Gaussian product bound. This code independently reuses our previously verified finite cubic Ewald implementation from qmbl_deterministic_heg/certify.py. The resulting dimensionless Madelung interval is [-2.8372974794808763,-2.837297479478507] when displayed to binary64, with actual bounds kept as exact fractions.

The endpoints are rounded down exactly to 1e-5 Ha/e (rational). A row is classified as useful only if that rounded value exceeds an outward upper enclosure of the elementary finite lower bound below. Table filtering is separate from the proof.

## Elementary finite comparison (not a thermodynamic assumption)

For a uniform normalized ball charge eta_R of radius R, Newton's theorem makes the free-space Coulomb deficit phi=1/r−(eta_R*eta_R*1/r) nonnegative, supported inside 2R. Its integral equals 4*pi*R²/5 by its zero-frequency Fourier limit; the regular part at the origin is −6/(5R), from the self-energy of a uniform ball. Periodize phi and remove its mean; all periodic image terms are nonnegative. The smeared periodic electrostatic energy including all particles and the uniform background is nonnegative by its q≠0 Fourier sum of squares. Restoring point particles with self term xi_L/2 costs at worst −3N/(5R)−N²*2*pi*R²/(5V): the first term is half the self deficit and the second is the pair-plus-self background deficit. Hence for this same *finite* QMBL Ewald convention, E_pot/N >= −3/(5R)−2*pi*n*R²/5. With R=r_s and n=3/(4*pi*r_s³), this is −0.9/r_s. The argument does not require distinct smearing balls to be nonoverlapping. The exact free kinetic minimum is the energy of the N/2 lowest integer reciprocal norms occupied in each spin; its certified interval is computed independently from the exact integer sum. Thus comparison is to T_min/N−0.9/r_s, with correct finite Hartree/electron units.

## Reproduction

Run python run.py from the package directory (two BLAS threads, NumPy plus standard library). The JSON-lines log includes norm, exact-support grid size, orbit count, reciprocal tail and scalar results; it also screens densities for which QMBL has no row. metadata.json pins the actual QMBL rows. The table generator selects only official IDs with positive certified improvement, leaving other candidates as negatives or unavailable rather than claiming new benchmarks. No external submission made.
