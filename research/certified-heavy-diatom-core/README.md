# Heavy homonuclear molecules: rigorous continuum parity-resolved core occupancy

Three original QMBL all-electron fixed-nuclei continuum geometries, each neutral; official sources from commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16 bundled unchanged with Apache license.

| Instance | Electron/spin counts | Previous total lower | New total lower |
|---|---:|---:|---:|
| C2-R2.34804_q0_s0_none | 12, 6+6 | -185.2510711915334 | -133.659968505047 |
| N2-R2.07927_q0_s0_none | 14, 7+7 | -274.7556998759696 | -201.796558853245 |
| O2-R2.28241_q0_s2_none | 16, 9+7 | -339.7252277480968 | -275.683384837057 |

Exact endpoint fractions and per-electron normalization in registry_rows.json; older exact registry pointers and totals in baseline.json. These are strict certified lower floors, not exact ground states, new upper estimates, or claims of literature-wide best. No finite-basis copies counted.

## Exact Coulomb coordinate dilation

For two identical nuclei of charge Z and separation R in Bohr, dilation x'=(Z/3)x and normalized unitary change of one-electron coordinate converts h_Z,R into (Z/3)^2 h_3,R' at R'=ZR/3. Indeed kinetic scales by (Z/3)^2 and nuclear −Z/r becomes −Z(Z/3)/r'=−(Z/3)^2·3/r'. This exact scaling applies only to the one-body operator; physical electron pair distances and nuclear Z²/R use original physical R. Prolate dimensionless xi,eta unchanged by dilation, so all dimensionless xi-feature moments computed with scaled-charge trial are the physical trial's exact dimensionless moments.

In scaled coordinates, the existing prolate Sturm and finite Legendre angular Schur theorem (SPECTRAL_THEOREM.md) provides global ground lower and a rank≤2 higher threshold ht, including absence of m≠0 states below ht. Exact normalized even and odd real m=0 trial energies below ht prove exactly two low states, one each parity. The stronger refinement certifies separate parity floors h_e,h_o by angular Schur inertia: zero negative eigenvalues in the selected m=0 reflection parity, with radial lower and positive tail. Other azimuths already excluded below ht by rank proof. Since low states belong to these parity sectors, each low orbital is bounded by its own certified h_j. Physical floors are scale times h_j and physical higher threshold scale times ht.

## Core occupation with two unequal lower energies and high valence counts

Write exact rank-one projections P_e,P_o onto the two parity core states; h_phys≥h1 I−G_e P_e−G_o P_o where G_j=(ht−h_j)scale, h1=ht scale. In each spin wedge^n, dΓ(P_j) is an orthogonal occupation projection; Pauli fixes maximum one per orbital. Full core occupation Π=N_e N_o. For n>=2,
dΓ(h)≥(h_e+h_o)scale+(n−2)h1+G_min(I−Π),
where G_min=min(G_e,G_o)>0 because any missing orbital costs at least G_min. Across both spin sectors with N=n_up+n_dn, base one-body lower=2(h_e+h_o)scale+(N−4)h1. Penalties give G_min(I−P_occ) for product full-core occupation P_occ. No full occupation of higher valence states is assumed; all remaining occupied levels use h1.

For normalized chi_j of parity j, exact core overlap squared≥1−eps_j, eps_j=(E_chi,j−h_j)/(ht−h_j). On a spin wedge space, rank-one occupation projection distance≤sqrt(eps_j): split by zero, one, or two occupancy of span{actual orbital,trial}; on zero/two both occupation projections coincide, on one the change is the one-particle projector difference tensored with exterior spectators. This valid even with many valence electrons.

**Sharper product distance.** Because both true and trial parity orbitals lie in orthogonal one-particle reflection parity subspaces H_even,H_odd, wedge^n decomposes as orthogonal direct sum of wedge^k H_even tensor wedge^(n−k) H_odd. On every such block, each occupation operator acts only on its corresponding parity factor. If P_j,Q_j are true/trial occupation projections in that factor then P_j Q_j P_j≥(1−eps_j) P_j and Q_j P_j Q_j≥(1−eps_j)Q_j, by the squared projection distance identity. Tensor across parity and both spin sectors, obtaining P_occ P_chi P_occ≥s P_occ and P_chi P_occ P_chi≥s P_chi where s=[(1−eps_e)(1−eps_o)]²; zero-dimension/zero-occupation factors are trivial. For orthogonal projections the squared norm of their difference is max(||P(I−Q)P||,||Q(I−P)Q||), so D=√(1−s) bounds their difference (outward rational). This is stronger than summing four separate orbital distances and does not require unknown valence orbitals. Thus trial-core replacement costs G_min D.

## Pair operator (opposite-only or all pairs)

Triangle at midpoint implies 1/r_ij≥2/[R(xi_i+xi_j)]. Use finite lower Laplace quadrature of 2/R times 1/s=integral exp(−ts)dt; three intervals on [0,T], two midpoint±b h nodes with weights h/2, rational b=288675/10^6. Lower by termwise cosh coefficient comparison, (2b)^2≤1/3 and 3^k≥2k+1. Discard positive tail. Weight sum 2T/R, all features f_k=exp(−t xi) nonnegative and at most one; parity invariant.

In each spin occupied-core subspace, compressed dΓ(f)=(μ_e+μ_o)I plus positive dΓ on all remaining valence orbitals orthogonal to core, μ_j=<chi_j|f|chi_j>. Thus opposite-spin interaction compression at least (μ_e+μ_o)^2 per feature, using tensor product positivity. For same spin, f tensor f restricted to wedge² is positive. Compression of its two-body lift in fully core-occupied sector has core-core scalar μ_e μ_o−|<chi_e|f|chi_o>|²=μ_e μ_o by parity, positive core-valence one-body operator obtained by contracting a positive two-body operator with each core orbital, and positive valence-valence lift. To verify the split, choose a one-particle orthonormal basis starting with core orbitals. Normal ordering within the occupied-core determinant fixes the core-core term; terms changing core occupations vanish. The residual core-valence contraction has nonnegative quadratic form Σ_j <chi_j∧v|f tensor f|chi_j∧v> for any valence v. Polarization defines a positive one-body matrix, whose second quantization is positive for arbitrary number of valence particles. Residual valence-valence matrix is restriction of positive f tensor f to valence wedge², hence positive lifted to any valence count. Extension to infinite valence Hilbert space by finite determinants/form continuity for bounded features. These facts do not assume any unknown valence orbital or spin symmetry besides the actual fixed counts.

All-pair W (each unordered pair exactly once) thus has p lower to P_chi W P_chi of Σ w[(μ_e+μ_o)^2+2μ_e μ_o] and norm upper M=N(N−1)/2 Σw. Opposite-only W instead p=Σ w(μ_e+μ_o)^2, M=n_up n_dn Σw, discarding same-spin positive repulsion. All p moments exact rational lower endpoints. All-pair has higher compression but larger M, so both are tested rather than assuming retaining more always helps this certificate.

For unit psi let x=||P_chi psi||, y=||Q psi||. Positivity and compression give sqrt(p)x <= ||sqrt(W)psi||+sqrt(M)y. If sqrt(p)x>=sqrt(M)y then energy G_min y²+||sqrt(W)psi||² >= p x²+(G_min+M)y²−2sqrt(pM)xy, bounded by λ=(p+G_min+M−sqrt((G_min+M−p)^2+4pM))/2. Otherwise energy >=G_min y²>G_min p/(M+p)>=λ by evaluating matrix at boundary. For p=0 trivial. The full lower is
2(h_e+h_o)scale+(N−4)h1+Z²/R+max(0,λ−G_min D).
The max is justified by an independent Pauli shell lower with all positive interactions discarded. All square roots outward, endpoints rounded downward. The older global ground floor + triangle projector distance results are retained as intermediate certificates and compared; refined parity projections sharply improve pair corrections (~0.44 physical Ha, while old ones often zero).

## Reproduction and limitations

Python standard library and SymPy for exact polynomial certificates. Optional proposing scripts certify.py and refine.py also require SciPy/NumPy. Independent replay checks official source SHA and exact spin populations/geometries; exact scaled geometry/charges, all global, rank and parity Sturm cells and Legendre LDL matrices; exact trial norm/energy and parity; both projector bound methods; all saved pair feature moments and both old/refined operator comparisons; exact selected endpoint and baseline. CLI:
    sha256sum -c SHA256SUMS
    python replay.py

Failed larger rank thresholds preserved in certify.log; all tested kernel choices and older negative corrections preserved. C2 selects T=.5 all-pair, N2/O2 T=.5 opposite-only, because norm penalty dominates for larger total pair count. Spectral rank threshold and occupied-core approximation are still far from resolving all valence correlation; do not claim phase or precise ground energy from these lower floors. 
