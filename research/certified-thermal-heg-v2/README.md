# Improved certified enclosure for thermal 3D homogeneous electron gas

Problem [p-0130](https://lefttosolve.com/physics/p/free-energy-of-the-uniform-electron-gas-at-r-s-2-and-tempera-p-0130): spin-unpolarized three-dimensional uniform electron gas (equal fixed spin populations), periodic cubic boxes with standard neutral Ewald convention, atomic units, r_s=2, physical temperature T=T_F. The thermodynamic-limit free energy per electron f satisfies

    -0.978967 <= f <= -0.621577  Hartree/electron.

Both ends improve our earlier rigorous ideal-reference enclosure [-0.980662,-0.6175871]. The problem's elementary enclosure is [-0.9807,-0.5306]. The new width is 0.357390, not the requested final 1% relative width; this is partial progress. No Monte Carlo estimate or finite-size fitting is used.

There are two independent improvements: (1) use an ideal Fermi reference canonical ensemble at a freely chosen **colder temperature** T'=0.89 T in the Gibbs variational upper bound, evaluating its entropy contribution at the true physical T; (2) retain a portion of the nonnegative short-range remainder in the electrostatic lower bound, using Golden-Thompson and negative association in the ideal thermal fermionic position process to certify a strictly extensive partition-function penalty.

## A. Canonical ideal gas in the thermodynamic limit

Write n=3/(4*pi*r_s^3)=3/(32*pi), k_F=(3*pi² n)^(1/3), T=T_F=k_F²/2. At a trial temperature T'=tau*T and fugacity z, set x=k/(k_F sqrt(tau)) and p_z(x)=z exp(-|x|²)/(1+z exp(-|x|²)). Define M_j(z)=integral_0^infinity x^j p_z(x) dx. The density equation is

    M_2(z) = 1/(3 tau^(3/2)).

Both spin species have momentum measure d³k/(2*pi)^3. Then the free kinetic energy per electron and ideal pressure at T' are

    u0(T') = 3*T*tau^(5/2)*M_4(z);
    P0(T')/n = 2*T*tau^(5/2)*M_4(z),

where the pressure follows by integrating x² log(1+z exp(-x²)) by parts. The ideal canonical free energy is f0(T')=T' log(z)-P0(T')/n. For the ideal canonical reference, entropy per electron is (u0(T')-f0(T'))/T'. Hence evaluating the reference state in the physical free energy functional at T (not T') gives

    u0(T') - T*s0(T') = T*[log(z)+tau^(3/2)*(3*tau-5)*M_4(z)].

At tau=1 this is the true ideal free energy f0(T).

We will use both canonical and grand-canonical ideal gases. In a finite box choose z_L to give expected N/2 electrons per spin. The ideal grand-canonical momentum occupations are independent Bernoulli variables with probabilities p_{z_L}(k/(k_F sqrt(tau))); conditioning each spin count to N/2 gives exactly the canonical ensemble. Density Riemann sums converge (Gaussian tails) and z_L→z by strict monotonicity. The count variance is asymptotic to c V with c>0 because the integral of p(1-p) is finite positive. A local central-limit estimate supplies probability (1+o(1))/sqrt(2*pi*variance) for the ideal count equaling its integer mean, and for any bounded shift of the mean after removing at most two modes. For clarity this follows by Fourier inversion: each centered Bernoulli's characteristic logarithm near zero is -p(1-p)t²/2+O(p(1-p)|t|³), uniformly in p; the modulus of the product on [-pi,pi] is bounded by exp(-2 sin²(t/2) sum p(1-p)). Rescale t by inverse standard deviation and use dominated convergence. Removing at most two factors changes variance by O(1), so the estimate is uniform in their momentum indices. Thus the canonical constraint costs only O(log V) in log partition function, establishing the ideal thermodynamic Legendre formula; fixed distinct mode pair occupations have ideal grand-canonical products times 1+o(1), uniformly.

## B. Improved upper bound: colder free reference

By the Gibbs variational principle use as trial density matrix the ideal canonical ensemble at tau=89/100. This has the required fixed spin populations and is a legitimate state regardless of its own temperature. The trial free energy at physical T is

    f <= T*[log(z)+tau^(3/2)*(3*tau-5)*M_4(z)] + f_x(T'),

where its Coulomb expectation per particle is purely exchange. The neutralizing background cancels the Hartree zero mode. In the thermodynamic limit,

    f_x(T') = -1/[n(2*pi)^6] integral_R3 integral_R3
                  4*pi/|k-q|² * p_z(k/(k_F sqrt(tau)))
                               * p_z(q/(k_F sqrt(tau))) d³k d³q.

The spin multiplicity 2 cancels the factor 1/2. For finite periodic Fourier modes q≠0, the ideal canonical density expectation satisfies <rho_q rho_-q>-N=-sum_{k,s}<n_{k,s} n_{k+q,s}>; the Madelung self term scales as O(1/L) per particle. Canonical pair occupations converge by the preceding estimate. Riemann convergence is justified by Gaussian tails, and the diagonal singularity is integrable: the reciprocal lattice sum of |k-q|^-2 over nonzero differences <=delta, divided by V, is bounded by C delta via shell counting. Remove small diagonal region and large momentum tails, then take regular Riemann sums.

### Algebraic certified evaluation

As in the previous proof, use y=exp(-|x|²), A=z/(1+z), and the nonnegative truncated geometric polynomial L_z(y):

    p_z = A*y/[1-A*(1-y)]
    L_z(y)=sum_{j=0}^{58} A^(j+1)*y*(1-y)^j
    0 <= p_z-L_z(y) <= A^60/(1-A)*y.

Expand L_z(y)=sum_m c_m y^m by binomial coefficients, exactly rational for rational z. Integrate Gaussian moments:

    integral_0^infty x² exp(-m x²) dx = sqrt(pi)/(4 m sqrt(m));
    integral_0^infty x⁴ exp(-m x²) dx = 3 sqrt(pi)/(8 m² sqrt(m)).

The remaining tail is bounded by its m=1 Gaussian moment. Monotonicity of M_2 in z and the interval arithmetic tests establish the ideal actual tau=1 fugacity in [0.9787678,0.9787680], and at tau=.89 in [1.225085729,1.225085731]. Monotonicity of M_4 and log bounds their respective moments on both brackets.

Using the colder lower fugacity ZL=1.225085729, p_z(x)>=L_ZL(exp(-|x|²))>=0. A direct Gaussian convolution yields

    integral d³x d³y 4*pi*exp(-m|x|²-n'|y|²)/|x-y|²
        = 8*pi^4/((m+n')sqrt(m n')).

Indeed set u=x-y, v=y+m u/(m+n'), integrate v and the radial singularity u. Scaling k_F sqrt(tau) restores a factor (k_F sqrt(tau))^4. Thus

    -f_x >= (3*k_F*tau²/8) sum_{m,n'} c_m c_n'/((m+n')sqrt(m n')).

All expansions and sign-aware arithmetic are exact rational intervals; the expanded coefficients need not individually be positive because the original polynomial is pointwise nonnegative. The interval program gives a colder ideal relative free energy between approximately -0.526466552512 and -0.526466550883, with certified exchange magnitude at least 0.095110462402. The resulting upper bound rounds outward to -0.621577. The improvement over the old reference is 0.0039899 Ha/e. The colder state has larger exchange magnitude, while entropy mismatch costs part of the gain; no claim of a fully optimized interacting Hartree-Fock state is necessary.

## C. Improved lower bound: retain the short-range positive Coulomb remainder

Choose ball smearing radius R=r_s=2. Let sigma_R be uniform normalized charge over a solid ball. Define the free-space nonnegative radial remainder

    h_R(r) = 1/r - [(1/r)*sigma_R*sigma_R](r).

Newton's theorem gives h_R>=0, supported on r<2R; h_R decreases in r since the radial derivative is -(1-M(r))/r² where M(r) is the enclosed mass of sigma_R*sigma_R. For x=r/R<=2 the ball convolution density is 3/(4*pi*R³)*(1-3x/4+x³/16). Integrating its radial potential gives the explicit formula

    h_R(r) = (1/R)*(1/x-6/5+x²/2-3*x³/16+x⁵/160),  0<x<=2.

For r>=2R set h_R=0.

For a periodic cube of side L>4R, write G_L for the periodic zero-mean Coulomb Green function; nonzero Fourier coefficients 4*pi/q², self constant gamma_L=lim_{r→0}(G_L(r)-1/r). The periodic Ewald energy V_N is sum over distinct pairs of G_L plus N gamma_L/2. Let h_R^per be periodicization of h_R. The exact identity

    G_L-(G_L*sigma_R*sigma_R) = h_R^per - C/V, C=4*pi*R²/5

follows from matching periodic Poisson equations and mean zero, where C=integral h_R. For instance Fourier near zero gives (4*pi/q²)(1-|sigma_hat_R(q)|²)→4*pi*R²/5 using the ball second moment 3R²/5. The smeared self interaction is 6/(5R) (twice the uniform-ball self energy). The energy of all smeared charges including their self terms, E_sm=(1/2) sum_{i,j}(G_L*sigma_R*sigma_R)(r_i-r_j), is nonnegative by its positive nonzero Fourier coefficients. Combining pair and self terms yields the exact finite-box decomposition

    V_N = E_sm + sum_{i<j} h_R^per(r_i-r_j)
                -N*(3/(5R)+2*pi*n*R²/5).

At R=r_s=2 the constant is 9/20 Ha/e. The previous lower bound simply dropped both positive terms. Retain enough of the short-range pair sum to obtain a stronger partition bound.

### C.1 Cell shifts count disjoint unlike-spin pair subsets

Set a=9/10 bohr. Tile the finite periodic cube into K^3 boxes with actual side a_L=L/K <=a for K=ceil(L/a). Then a_L→a. Let U_i and D_i count respective up/down positions in cell i (indices modulo K). For each fixed displacement d∈Z³ for which

    a sqrt((|d_x|+1)^2+(|d_y|+1)^2+(|d_z|+1)^2) < 2R,

choose a positive rigorous rational h_d not exceeding h_R at this maximum distance. Between points in cells i and i+d one periodic image separation is at most this distance, hence h_R^per>=h_d. Different d count each marked unlike-spin pair at most once once K is larger than twice the maximum d used. Discard same-spin pairs and all remaining positive terms. Then

    V_N >= -9N/20 + sum_d h_d * sum_i U_i D_{i+d}.

The code considers d∈[-6,6]^3, takes an integer-square-root upward bound on the distance, evaluates h_R exactly at that rational distance (monotonicity), and keeps 99 positive h_d. Their rational sum H is positive, approximately 0.5309001858769565 Ha. No unbounded spatial tail is required; discarded terms are nonnegative.

### C.2 Golden-Thompson and ideal DPP bounds

Let Z_N be the interacting canonical partition function at physical T, and Z0_N the ideal canonical partition function. Golden-Thompson on the fixed-spin antisymmetric Hilbert space gives

    Z_N <= Tr(exp(-Tkin/T)*exp(-V_N/T))
        <= Z0_N * exp(9N/(20T)) *
            E0_can[exp(-sum_d h_d sum_i U_i D_{i+d}/T)].

Here E0_can is the ideal canonical position law, the diagonal of its normalized Gibbs density matrix. To justify Golden-Thompson for the unbounded operators, first truncate V_N from above, making the potential bounded for finite N (it is bounded below by the electrostatic inequality). Compress to finite kinetic spectral subspaces and apply the standard finite-dimensional Golden-Thompson inequality. The Ritz eigenvalues converge to the bounded-perturbation spectrum, while the right trace converges by uniformly bounded exponential of the compressed potential (strong convergence via its power series) and summable ideal Boltzmann weights. Then remove the potential truncation by increasing quadratic forms and dominated trace convergence, since all kinetic-plus-potential eigenvalues are bounded below by the corresponding free eigenvalue minus 9N/20. The right trace converges by the diagonal ideal law and dominated convergence. This proves the displayed inequality in the finite canonical continuum problem.

At physical T choose finite ideal grand-canonical fugacity for exact mean N/2 per spin as in part A. Its spin-marked position process is determinantal on the disjoint union of two copies of the torus; the correlation kernel is block diagonal, each block

    K(x,y)=(1/V) sum_k p_k exp(i k·(x-y)),

with eigenvalues 0<p_k<1. These kernels are locally trace class positive contractions. The spin processes are independent. We use the negative-association theorem for continuous determinantal point processes: Russell Lyons, *Determinantal Probability: Basic Properties and Conjectures*, arXiv:1406.2707, [Theorem 3.7](https://arxiv.org/pdf/1406.2707) (2014). It states that bounded increasing functions measurable on disjoint sets have nonpositive covariance. By changing signs it holds also for decreasing functions; by induction, the expected product of nonnegative decreasing factors on mutually disjoint marked regions is bounded by the product of expectations. Also the count in a region is a sum of independent Bernoulli variables whose parameters are the eigenvalues of the restricted kernel, so its empty probability is det(I-K_region) <= exp(-Tr K_region). This follows directly by the determinantal generating function; see the same work for determinantal constructions.

For each shift d, the factors exp(-(H/T) U_i D_{i+d}) depend on mutually disjoint marked sets: each up cell and each down cell is used exactly once. They are nonnegative bounded decreasing functions. Their expectations are each bounded using spin independence and translation invariance. Let lambda_L=n a_L³/2. Each spin cell has mean count lambda_L and P(count>=1)>=1-exp(-lambda_L). Therefore

    E0_grand[exp(-(H/T) U_i D_{i+d})]
       <= 1 - (1-exp(-H/T))*(1-exp(-lambda_L))² = Q_L.

Indeed the factor is at most exp(-H/T) if both counts are positive, and at most 1 otherwise. Negative association gives E0_grand[exp(-(H/T) sum_i U_i D_{i+d})] <= Q_L^(K³).

To combine all shifts without assuming independence between shifts, apply generalized Holder with weights w_d=h_d/H (positive and sum 1). Define g_d=exp(-(H/T) sum_i U_i D_{i+d}); then exp(-sum_d h_d sum_i U_i D_{i+d}/T)=product_d g_d^{w_d}. Holder gives

    E0_grand[product_d g_d^{w_d}]
       <= product_d (E0_grand[g_d])^{w_d}
       <= Q_L^(K³).

The ideal canonical law is exactly the grand position law conditioned on N_up=N_down=N/2 (fixed total per spin). For a nonnegative function its canonical expectation is at most its grand expectation divided by this conditioning-event probability. Part A's independent Bernoulli local CLT shows the latter probability loses only O(log V) in the logarithm. Thus the thermodynamic-limit log penalty per electron is at least -(T/(n*a³)) log(Q), where lambda=n a³/2 and Q=1-(1-exp(-H/T))*(1-exp(-lambda))².

Finally,

    f >= f0(T)-9/20 - T/(n*a³)*log(Q)
      >= f0(T)-9/20 + T/(n*a³)*(1-exp(-H/T))*(1-exp(-lambda))².

The last inequality uses -log(1-y)>=y for 0<=y<1. This is a strictly positive extensive free-energy lower correction without assumptions of independent cells, classical distinguishability, or uncontrolled approximations.

### C.3 Certified lower numerical evaluation

The code obtains f0(T) from the tau=1 ideal moments already described and encloses all constants and the 99-shift sum using rational interval arithmetic. The two exp(-x) terms have 0<=x<10 and are bounded by alternating Taylor evaluation after the monotonically decreasing tail, with exact endpoint rational rounding. The rigorous positive correction is at least 0.001695050012485 Ha/e (display decimal truncated for readability). The rounded lower endpoint improves to -0.978967, above the previous lower -0.980662.

## D. Reproduction and accuracy

Run `python run.py` (Python standard library only, one core; no external data or network). Pi enclosure uses Machin identity with exact arctan alternating remainders. Square roots use integer floor of scaled exact numerator/denominator, then one-unit upper increment. k_F bracket is checked by cubing against pi; log z via atanh geometric series with explicit remainder. All numerical operations determining the bounds are Fraction/integer interval arithmetic; float conversion only prints diagnostic displays. Bounds are rounded outward to rational multiples 1e-7. Last JSON line:

    {"interval":["-978967/1000000","-621577/1000000"]}

The thermodynamic-limit inequalities, not just numerical intervals, are proved above. The target 1% width remains open.
