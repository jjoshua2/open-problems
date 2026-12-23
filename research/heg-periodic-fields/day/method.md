# Independent energy and triangular density fields

## 54 electrons

[Oracle](oracle.py) reads the two parameter files and uses the [same wavefunction definition](../follow/method.md). Production paths do not load the native determinant, gradient, density, projection, Ewald or Markov kernels. It expands orbit representatives by signed permutations, constructs the actual spin-rotated determinants using 18 polar nodes and differentiates the signed sum in CPU PyTorch float64. Ewald uses a different split, $3.35/L$. [Checks](data/oracleChecks.json) compare gradients and potentials on 16 held configurations and full autograd kinetic traces at both signs. This tests agreement for the specified state. Parameter provenance and Hamiltonian convention are shared.

[Chains](chain3.py) use Philox seeds, two Langevin scales with a smooth saturating proposal drift, random up/down swaps, independent global recoloring and two initial widths. The alternative primitive integration basis is $L/3$ times $(1,0,0),(0,1,0),(1/2,1/2,1/2)$. The endpoint/midpoint proposal uses .12/.76/.12 probabilities and a wrapped Gaussian of width .136 with 1.5% uniform mass. Its image sum uses ±3. With signed product weight w over the mixture density, periodic integration by parts gives

$$
E=\frac{\sum w(V+K g_-\cdot g_+)}{\sum w},\qquad
g_\pm=\nabla\log|\Psi(X\pm u/2)|,\quad K=5\cdot10^5/(Nr_s^2).
$$

Positions are scaled by $r_s$, energy in µHa per electron, $V=10^6 V_{\rm Ewald}/(Nr_s)$. For any smooth periodic vector field F the same weighted integral of
$K[\nabla\cdot F+(g_-+g_+)\cdot F]$ vanishes by integrating the divergence of the **signed product** times F. [Variance reduction](report3.py) subtracts a linear combination of these zero integrals, fitted only on adapt by regularized least squares on the signed ratio influence. Features are radial pair displacements with Gaussian bumps times a compact taper and the gradients of low density stars. Neither this estimator nor the raw gradient estimate uses the local Laplacian. Report both and the fitted combination itself. The latter is a check on equilibrium.

## Faster exact spin sampling

At $t_0=1/2$ define $M_0=[A,SB]$ with $S_{ii}=\pm1/2$ for down/up. Write $W=M_0^{-1}$ and $C=WB$ partitioned into A and B rows. Then $M=M_0-\delta B[0,I]$ for $\delta=t-t_0$. The determinant lemma gives $\det M=\det M_0\det(I-\delta C_B)$. Put $R=(I-\delta C_B)^{-1}$. Let H and U be the signed quadrature averages of R and $\delta R$ respectively. Differentiating with respect to the original orbital entries, the needed inverse matrices are

$$
W_A+C_A U W_B,\qquad H W_B S-U W_B.
$$

This follows from Woodbury and $I+\delta C_B R=R$. [Sampling](reduce.h) does one full inversion and solves half-size pencils for drift. A bad pivot or cancellation falls back to the original integrator. Local energies still use full quadrature. [Checks](data/planeChecks.json) cover direct comparison, the twist signs and the primitive translation cell. Only the collinear case is covered.

## Equilibrium

[HMC](sample2.py) uses unit Gaussian momenta, force twice the log-amplitude gradient, a reversible leapfrog trajectory and an exact Metropolis correction. Spins use the assignment proposal from the [previous round](../follow/method.md). In addition to the raw kinetic residual for pinned log amplitude $\ell$, $g=\nabla\ell$, define $H=(1+|g|^2/(5N))^{-1}$ and $e=g/|g|$. The pinned expectation of

$$
-KH[\Delta\ell+2|g|^2-2(1-H)e^T(\nabla^2\ell)e]
$$

is zero by integrating $\nabla\cdot(|\Psi|^2 H g)$. The multiplier suppresses the nodal pole. Use a central directional difference of gradients at step .00002 and a half-step check. Keep this diagnostic separate from the signed translation kinetic balance and from the variational energy. The step-size test changes .124 × 5 to .088 × 7 with almost fixed trajectory length.

## From 64 to 128

Use the first reciprocal lattice star $\{G\}$, one of each inversion pair. Include all allowed $0<|q|\le1.3 |G|$. [Density correction](densities.py) sums

$$
\frac{a(q)}{N |q|^{3/2}}|\rho_q|^2,\qquad
\frac{b(k,G)}{N^2}\mathrm{Re}\,(\rho_k\rho_{-k-G}\rho_G).
$$

The first sum uses a half-plane. The second uses unordered pairs of nonzero legs with a designated G and weight 1/2 for coincident legs. Pair coefficients live on the triangular symmetry wedge, with radial and angular dependence. For the cubic sums fold $(k+G/2)/|G|$ into absolute parallel and transverse coordinates by reflection and interchange. Use the exact grid knots at 64, interpolate coefficients linearly on their Delaunay triangulation, and extend by nearest value beyond the hull. The same rule applies at both final twists. The 128-specific fit labels a different experiment. The [C++ product rule](fourier.cpp) and [derivative checks](data/densityChecks.json) cover both cells. Ridge fits and the scalar signed reweighting identity follow the [previous derivation](../follow/method.md). Finite-step estimates are conditional on the fitted parameters.
