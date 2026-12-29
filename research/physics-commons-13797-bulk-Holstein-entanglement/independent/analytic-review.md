# Independent analytic audit: Thermodynamic Holstein separability separation, Physics Commons #13797

Reviewed the live statement at https://github.com/OpenRSI-Foundation/physics-commons/issues/13797 (issue created 2026-12-29T14:31:08Z; status open/needs-review), and the supplied frozen O4 trial and Dreamer derivation. **Analytic and endpoint arithmetic PASS, conditional on the independent integer-vector contraction confirming the input numerator and norm.** This review does not claim to have independently contracted the 2,970-vector witness; that task is separate.

## Full form and trace-closed separability
L even ≥4, N=L/2, t=ω=1, g=3/2, unshifted n coupling, no zero-point, signed seam σ=(-1)^(N+1). Let A=Σ b†b. In fixed finite electronic space T is bounded. Each n_i has norm 1 and commutes with phonons; Cauchy on the vectors n_i ψ and b_i ψ yields relative form bound of gΣ n_i(b_i+b_i†) by ε⟨A⟩+g² L/ε·||ψ||² (any ε>0). Thus the closed semibounded H form has domain of A^{1/2}; H+C and A+1 are comparable positive forms. Finite energy of a density σ implies finite tr(Aσ).

For a product of density matrices with fixed electronic number N, let ρ_i=tr(n_i σ_e) and γ the CAR one-particle density 0≤γ≤I, trγ=N. Completing the *scalar* oscillator square for the product expectation gives E≥Tr(Tγ)−aΣρ_i² where a=g²=9/4. This requires no restriction to real electronic orbitals, pure products, uncorrelated electronic or phonon factors, nor finite oscillator support. Finite mixtures obey any uniform lower bound as well.

For general finite-energy σ in the trace-norm closed convex hull, take phonon-only projection P_K=1_{A≤K}, tensored with electron identity. For q_K=tr(P_K σ)>0, σ_K=P_K σ P_K/q_K remains in the trace-closed separable set: approximate σ by finite convex products; a local bounded filter sends each to a positive scalar times another product, so normalization and trace convergence preserve closure. The filtered range is finite-dimensional. Its energy expectation is the continuous expectation of bounded P_K H P_K, and every normalized filtered convex approximation obeys the lower bound. Finally P_K→I in weighted A^{1/2} graph norm. For any spectral decomposition σ=Σ p_j|ψ_j><ψ_j|, finite tr(Aσ) and dominated convergence give Σ p_j||(1−P_K)ψ_j||_{A+1}²→0. H form continuity implies tr(H P_K σ P_K)→tr(H σ), and q_K→1. No appeal to unbounded-energy continuity in trace norm alone. Equality of the finite product optimum follows if needed: concave continuous functional over compact convex γ-set attains a minimum at rank-N projection; realize it by Slater determinant and phonon coherent displacements −gρ_i. The lower itself requires only the inclusion 0≤γ≤I.

## Cauchy and spectral bound, independent derivation
Set x_i=ρ_i−1/2, Σ x_i=0. Then product functional =−aL/4+Tr(Tγ)−aΣx_i². Exact scalar identity −a x²=inf_{d∈R}(dx+d²/(4a)). For diagonal D, joint inf in γ,D gives Tr((T+D)γ)−Tr D/2+Tr D²/(4a)−aL/4. At fixed D the γ inf is lowest N eigenvalue sum by Ky Fan/eigenbasis occupancy. Even without assuming equal positive and negative eigenvalue counts, for each eigenvalue λ, λ(g−1/2)≥−|λ|/2 for 0≤g≤1. Hence subtracting Tr D/2 (Tr T=0) bounds this below by −Tr|T+D|/2. For L≥4, T has two distinct unit-modulus neighbors per row, no diagonal, Tr T²=2L including AP. Cross Tr(TD)=0. Cauchy gives Tr|T+D|≤√(LTr(T+D)²)=L√(2+y), y=Tr D²/L. Thus E_sep/L≥inf_{y≥0}[−a/4+y/(4a)−√(2+y)/2]. With z=√(2+y), expression = (z−a)²/(4a)−a/2−1/(2a). Since a=9/4≥√2, exact inf −97/72 (y=49/16), no approximate calculus or optimizer assumptions.

## Physical trial and seams
All-domain O4 normalized finite-occupation vector has exactly two electrons; oscillator parity changes sign of centered coupling without energy change. Writing b=a_i−g/2 (new annihilator a_i), the unshifted Hamiltonian becomes centered +g(n−1/2)(a_i+a_i†) plus g² L/4−g² N = −g² L/4 in the fixed half sector. Therefore shift from centered Rayleigh is −9/16 per site. Supplied centered numerator qnum=−128208873664652100413732, norm=100000001991243, Dscale=100000000. Original per-site directed upper=(qnum−9 Dscale norm)/(16 Dscale norm)=-54552218864192700103433/40000000796497200000000, strictly below −1363805/1000000 by 17777925836257433/40000000796497200000000.

Use ordered wedge tensor products of fixed-number block states (and independent phonons) in the physical fixed-N Fock sector. For any seam between distinct tiles, hop changes local particle numbers by +1 and −1, so bra and ket lie in orthogonal joint eigenspaces. This gives zero expectation regardless of fermion CAR sign or AP physical hopping coefficient. Each tile has open internal hopping exactly as witness. For L=4m, m≥2 (not a single O4 tile on L4 ring), use m tiles. For L=4m+2, m≥1, add a two-site block with one localized electron and coherent phonons −g on occupied site, zero on other. Exact local energy −g²=−9/4, hopping zero. Closing seam connects distinct tiles and also gives zero. Both constructions have total N=L/2 and in full form domain.

Let u=1363805/1000000. E_sep−E0≥(u−97/72)L for 4m≥8 and ≥(u−97/72)L−(2u−9/4) for 4m+2≥6. Here u−97/72=29849/1800000, leftover penalty=47761/100000. Thus liminf over all even sizes ≥29849/1800000>.01658. At L=74 density ≥168641/16650000 and excess over .01 is 2141/16650000>0, monotonically increasing for L=4m+2 thereafter. For L multiple 4 density constant ≥29849/1800000. Therefore every even L≥74 satisfies strict >.01; L16/32 already satisfy milestone. No claim about L4 from tile construction. This is a class-energy difference, not an excited eigenvalue gap, entropy amount, CDW order or phase.

## Additional analytic scalar reduction (not required for bulk proof; no new numerical endpoints)
For any even signed ring with bipartition J=diag((-1)^i), JTJ=−T and JDJ=D. Let K=T+D. Average K² and JK²J; concavity of Tr√ on positive semidefinite matrices gives Tr|K|≤Tr√(T²+D²). Average conjugations of T²+D² by signed cyclic translation, which commutes with T and permutes the diagonal of D², yielding Tr√(T²+D²)≤Tr√(T²+yI). Both inequalities attained by D=√y J: anticommutator zero and D²=yI. The block matrix K has paired eigenvalues ±√(s_i²+y) for singular values s_i of the bipartite hopping block (SVD, equal sublattice size), including zero-pair case, so lowest-half Ky Fan is exactly −Tr|K|/2 after subtraction of half trace. Taking inf over fields, the exact physical separable energy reduces to single real variable y≥0:
E_sep= min_y [−a L/4+Ly/(4a)−(1/2)Tr√(T²+y I)].
No unproved choice of staggered global ansatz: both upper and lower via variational identities and attained field. No need to assume differentiability at y=0. Numerical P6/AP8 values from checkpoint not independently certified here. This can remove separable-side optimization for an independent future finite gap certificate.

## Exact receipt
{
  "16": {
    "gap": "29849/112500",
    "density": "29849/1800000",
    "above001": "11849/1800000"
  },
  "32": {
    "gap": "29849/56250",
    "density": "29849/1800000",
    "above001": "11849/1800000"
  },
  "72": {
    "gap": "29849/25000",
    "density": "29849/1800000",
    "above001": "11849/1800000"
  },
  "74": {
    "gap": "168641/225000",
    "density": "168641/16650000",
    "above001": "2141/16650000"
  },
  "78": {
    "gap": "122377/150000",
    "density": "122377/11700000",
    "above001": "5377/11700000"
  },
  "upper": "-54552218864192700103433/40000000796497200000000",
  "upperApprox": -1.3638054444481373,
  "marginTileBound": "17777925836257433/40000000796497200000000",
  "delta": "29849/1800000",
  "leftoverPenalty": "47761/100000"
}

No external posting, issue update, registry edit, or VM access performed.
