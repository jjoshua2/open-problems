# Four-electron continuum molecular lower via spin-specific core occupation

Official actual LiH instance Molecule/HLi-R3.01411_q0_s0_none, QMBL pinned commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16, exact source blob ba4e9b5f1d67fa39e9fc9085731db1ab1fa12e64, exact R=3.0141131686812734 Bohr (not rounded ID). Neutral continuum all-electron Hamiltonian with 2 up, 2 down electrons. Nucleus Li charge 3 and H charge 1; nuclear energy 3/R. Source JSON and license bundled.

**Previous total floor −15.629689661907; new certified total floor −11.780555587750.** The listed approximate energy is −8.070272445678711 ±0.000103631 total. This closes about half the previous gap; there is no claim that the new floor is optimal or is a literature record. The physical per-electron normalization divides total by four.

The exact spectral one-body certificate in spectral.json verifies h>=h0=−4.83214, with at most one one-body state below h1=−1.685. A trial has exact Rayleigh near −4.8321297835693064<h1, so exactly one such spectral state exists. See SPECTRAL_THEOREM.md for prolate coordinate, form core, factorization, negative index and angular finite-tail Schur proofs. The same theorem handles the new nuclear charge and distance. No molecular ground-state trial is assumed.

## Pauli shell floor and occupancy penalty

One-body h>=h1 I − G P, G=h1−h0>0, P rank-one low spectral projector. On the antisymmetric two-electron space for either spin, dΓ(P) equals orthogonal projection Π onto determinants with the core occupied: number eigenvalues are 0 or 1. Thus dΓ(h)>=h0+h1+G(I−Π). The complete fixed-spin four-electron space is the tensor product of the two antisymmetric spaces, and the sum of penalties is at least G(I−Π_up⊗Π_dn). Write P_occ=Π_up⊗Π_dn.

The normalized real prolate trial chi has projector distance sin(angle)<=sqrt(eps), eps=(E_chi−h0)/G via h>=h0+G(I−P). On wedge² of the one-electron space, the difference of the two core occupation projectors has norm <=sqrt(eps): decompose by occupation of the at most two-dimensional span of the true core and trial; on its zero-occupation component both projectors are zero, on its two-occupation component both are identity, on its single-occupation component the difference is precisely the one-particle projector difference tensored with the spectator. If true and trial coincide the claim is trivial. Product of the two spin projectors costs at most 2 sqrt(eps)=D by expanding the difference. Therefore replace the unknown low-space P_occ by trial-core P_chi at operator cost GD.

## Positive pair compression, retaining opposite-spin interactions

Around Li let r_i be electron distance. Triangle gives 1/r_ij>=1/(r_i+r_j). The exact lower quadrature of 1/s=integral_0^infty exp(−ts)dt uses 3 segments on [0,T], two nodes midpoint±b h, weights h/2, b=288675/10^6. Even-power cosh series compare term by term with uniform exponential average because (2b)^2<=1/3 and 3^k>=2k+1; dropping positive tail preserves lower. Define f_k(r)=exp(−t_k r) and W=sum_k w_k dΓ_up(f_k)dΓ_dn(f_k), hence W is nonnegative and lower than the sum of all four opposite-spin pair Coulomb terms. The two same-spin Coulomb terms are discarded, not double counted. Because 0<=f_k<=1 and weights sum T, 0<=W<=M I with M=4T.

On each spin's trial-core occupied subspace the compression of dΓ(f_k) is μ_k I plus the positive compression of f_k on the remaining valence orbital, μ_k=<chi|f_k|chi>. This follows by writing a state chi wedge v, v orthogonal to chi: one-body off-diagonal core-valence matrix elements change occupation and disappear after compression; orthogonal valence operator is positive. In different spin sectors these compressions tensor, so P_chi W P_chi>=p P_chi with p=sum w_k μ_k² lower-bounded by exact moments. This does not assume unknown valence wavefunctions or exchange between opposite-spin electrons.

Combining the inequalities:
H >= 2(h0+h1)+3/R + G(I−P_chi)+W − GD.
Also H >= 2(h0+h1)+3/R without any correction because all discarded pair terms are nonnegative.

To lower T_op=GQ+W, for normalized psi write x=||P_chi psi||, y=||Q psi||, x²+y²=1. Positivity and compression imply sqrt(p)x<=||sqrt(W)psi||+sqrt(M)y by triangle. A simple Cauchy consequence T_op>=pG/(G+M+p). Sharper: if sqrt(p)x>=sqrt(M)y, the energy is at least
p x² + (G+M)y² −2sqrt(pM)xy,
whose smallest matrix eigenvalue is λ=(p+G+M−sqrt((G+M−p)^2+4pM))/2. If sqrt(p)x<sqrt(M)y, then energy>=G y²>Gp/(M+p)>=λ, the last inequality by evaluating that same matrix on boundary x/y=sqrt(M/p) (if p=0 simply λ=0). The resulting total floor is baseline+max(0, λ−GD). All square roots rounded outward rationally, selected total rounded downward at 10^-12. The final selected T=1; T=.5,1.5,2,2.5,3 were weaker; their exact certificates retained in pair.json.

## Exact arithmetic replay

Real rational one-body separated trial uses chi=exp(−p(xi−1))P(xi−1)Q(eta). Distances r_A=R(xi+eta)/2. Normalize by integral (xi²−eta²)chi²; kinetic and nuclear terms evaluated by polynomial moments and positive factorial radial integrals. Feature moments reduce to angular polynomial-exponential integrals and exact rational factorial radial integrals. Generator uses exact Taylor and rigorous remainder for angular exponent, outward rounding; independent checker uses direct angular moment recurrence for sufficiently large b, small-b exact Taylor with explicit remainder, and independent radial factorial expansions. Independent kinetic replay uses second-derivative form rather than first-derivative squared. These have already been applied to the earlier two-electron molecular proof, but the new core-occupation and pair compression argument is new here.

Use Python with SymPy (for exact Sturm polynomial expansion) and standard library; optional numerical proposing script certify.py also needs SciPy/NumPy. From clean extraction:
  sha256sum -c SHA256SUMS
  python replay.py

Replayer verifies actual source hash, geometry and spin, all Sturm cells and Legendre LDL counts, exact trial Rayleigh, orthogonal-projector error, quadrature moments, both operator floors, exact historical comparator and final outward selected row. Numerical trial/gap optimization used only to propose witnesses; not required for replay. Spectral theorem and selected certificates are immutable inputs. No automatic duplicate finite-basis transfers are included.
