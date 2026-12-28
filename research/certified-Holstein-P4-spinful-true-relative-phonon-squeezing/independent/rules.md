# QMBL rules

Release 0.4.0 (2026-10-08). This file on `main` can contain changes made after that
release. Each accept or reject of a row cites a clause of this file.

## 1. Scope

QMBL has five tracks. Each covers ground-state energies computed by any method.

- Track 1: lattice Hamiltonians, on finite clusters and on the infinite lattice (the
  thermodynamic limit, §14). Since 2026-11-11 it includes the electron-phonon, Kondo, boson and
  lattice gauge theory families of §2.1.
- Track 2: the homogeneous electron gas in a periodic cell, in two and three dimensions (§12).
- Track 3: atoms, molecules and solids: the hydrogen chains and square hydrogen sheets, atoms,
  molecules at fixed geometry and periodic solids, each in a stated basis set or basis-free (§13).
  Basis-free (continuum) atoms and molecules are in scope since 2026-11-11.
- Track 4: the fractional quantum Hall effect: electrons in a Landau level on the sphere and the
  torus (§15, 2026-11-11).
- Track 5: electrons in a two-dimensional harmonic trap, the 2D quantum dot (§16, 2026-11-11).

A row is a claim about one (Hamiltonian instance, method) pair.

Out of scope for now: real-time dynamics, finite temperature, continuum models of moiré
materials, active-space model Hamiltonians given as integral files (FCIDUMP), relativistic
Hamiltonians, multi-layer FQH systems, screened FQH interactions, Landau-level mixing above the
lowest level (§15.1), and quantum dots in a magnetic field or in a potential other than the
harmonic trap. Each needs its own instance definition (§12 is the pattern). Tracks 2 to 5 rank
by energy like track 1 and compute no V-score (§12.2, §13.2, §15.2, §16.2).

Track 2 opened on 2026-10-16 and track 3 on 2026-10-25 (hydrogen chains and sheets; §13
defined on 2026-10-20). The families of §2.1 dated 2026-11-11, track 3's atoms, molecules and
solids, and tracks 4 and 5 were defined on 2026-11-11.

## 2. Instances

An instance is a fully specified Hamiltonian: model, lattice, site count, boundary
conditions, and every coupling. Rows are comparable only within an instance.

Instance identity is part of the claim. A submitter asserting a record must state the
symmetry sector and particle number. If a paper's number is from a different sector, the
row moves to the instance of that sector and does not compete here.

### 2.1 Instance names

An instance id reads `Model/lattice_N_boundary_couplings`, the form VarBench uses:
`J1J2/square_100_P_0.5`. The boundary is `P` (periodic), `O` (open), `PO` (a cylinder, periodic in
one direction and open in the other), `PA`, or `A` (antiperiodic along a ladder's legs and open
across them, the t-J family below). A lattice name with a cluster after a hyphen
(`kagome-36a`, `rectangular-10x20`, `honeycomb-4x4`) names a cluster. The cluster's shape is part
of the instance, because two clusters with the same site count are two Hamiltonians.

The honeycomb and Shastry-Sutherland families (2026-10-20):

- `Kitaev/honeycomb-<cluster>_N_<b>_K<K>[_J<J>][_G<Γ>]`: the K-J-Γ model on the honeycomb lattice
  (§5). The id carries the sign of K. J and Γ are written only when they are not zero.
- `ShastrySutherland/<cluster>_N_<b>_J<J>_Jd<Jd>`: J on the bonds of the square lattice, Jd on the
  orthogonal dimers. Sources call the dimer coupling J, J', J1 or J2. A source's coupling is
  mapped by the bond it sits on, never by its letter.
- `J1J2/honeycomb-<cluster>_N_<b>_<J2>[_J3<J3>]`, and `Heisenberg/honeycomb-<cluster>_N_<b>` at
  J2 = J3 = 0: the J1-J2(-J3) Heisenberg model on the honeycomb lattice, with J1 = 1.

Clusters:

- `honeycomb-LxL` is a rhombic cluster of L x L two-site unit cells (N = 2 L²).
- Any other cluster is named for its source (`honeycomb-hex24`, the 24-site hexagonal supercell;
  `square-tilted`, the 32-site square cluster tilted by 45 degrees). The instance's `cluster` field
  states the shape and where the source defines it.
- A cluster the source does not define, or defines inconsistently, creates no instance. Its rows
  wait until the shape is known.

Couplings are normalised in the S = σ/2 form of §5 (2026-10-21), so Hamiltonians that differ only
by an overall factor share one instance:

- Kitaev: |K| = 1. The id keeps the sign of K (`K-1`, `K1`), and J and Γ are in units of |K|.
- Shastry-Sutherland: Jd = 1 on the dimer bond, and J is the ratio J/Jd.
- Honeycomb J1-J2-J3: J1 = 1.
- t-J: t = 1 (below).

A source whose Hamiltonian is the instance's times a factor prints its energies times that
factor. A source that writes Pauli matrices with coupling c has |K| = 4|c| in the S = σ/2 form.
The loader divides the energy, its error bar and its variance by the factor, never by hand. The
row keeps the factor and the source's couplings in `normalised`, and `reported_as` keeps the
printed number.

The t-J family (2026-10-22):

The t-J model, with nearest-neighbour hopping t and, where a source has them, next-nearest (t') and
third-neighbour (t'') hopping:

`H = -t sum_<ij>,s P(c+_is c_js + h.c.)P - t' sum_<<ij>>,s P(...)P - t'' sum_<<<ij>>>,s P(...)P + J sum_<ij> (S_i.S_j - n_i n_j / 4)`

P removes doubly occupied sites and S = sigma/2. A model with any further term (three-site hopping,
ring exchange, a J2 spin coupling, phonons, a flux, disorder, Jz anisotropy, a Coulomb V, SU(N)
spins, bosons) is not in the family. Zero holes is the Heisenberg model, not a t-J instance.

- Id: `tJ/<lattice>_N_<b>_h<holes>_J<J>[_tp<t'>][_tpp<t''>]`, for example `tJ/square_26_P_h2_J0.4`.
  The electron numbers are N_up = N_dn, or N_up = N_dn + 1 for an odd electron count; the ground
  state of every total spin S has a member there, so the instance's energy is the ground state at
  that electron number.
- Couplings are normalised to t = 1 (2026-10-22, as for the families above): J, t' and t'' are
  ratios to t. A source in units of J (t/J = 3) has a Hamiltonian t times the instance's; the loader
  divides its energies, error bars and variances by that factor and the row keeps it in
  `normalised`. Never by hand.
- Signs: the id carries t' and t'' for H written as above with t > 0. On a bipartite cluster the
  gauge c_i -> (-1)^i c_i changes the sign of t and of no same-sublattice hopping, so a source with
  t < 0 maps onto t = 1 with its t' and t'' unchanged. An electron-doped model written through the
  electron-hole transformation (hole operators, all t_ij reversed) is a t-J model with one particle
  per carrier fewer than half filling; its carriers are the instance's holes.
- The exchange term carries -n_i n_j / 4. With more than one hole, or one hole on a cluster whose
  sites differ in coordination, the sum of n_i n_j over bonds is not a constant, so a source that
  writes J sum S_i.S_j alone is a different Hamiltonian, not a shifted one. Its rows wait for
  instances of their own (§5); none is created yet.
- Clusters: `chain`, `ladder-WxL` (W legs, L rungs, open across the legs), `rectangular-WxL`
  (VarBench's naming; `PO` is periodic along W), `square` and `triangular` for square-shaped
  clusters, and a cluster named for its source otherwise (`honeycomb-flake24`). A periodic square
  cluster of N sites where N = a^2 + b^2 has one square shape is that cluster, with edge vectors
  (a, b) and (-b, a): 18 is (3, 3), 26 is (5, 1), 32 is (4, 4). The instance's `cluster` field states
  the shape and where the source defines it. A cluster or boundary the source does not state creates
  no instance; its rows wait until it is known (SWEEP.md, 2026-10-22).
- Boundary: `P`, `O` and `PO` as in VarBench, and `A`: antiperiodic along a ladder's legs and open
  across them. Periodic means the hopping across the boundary has the sign of every other hopping in
  the Hamiltonian as written; a source that applies a phase at the boundary (0 or pi, a twist) states
  which one, or its rows wait.
- Not rows: energies per hole relative to the undoped cluster (e_h = [E(N_h) - E(0)] / N_h),
  binding energies, extrapolations to infinite size, and sector minima other than the ground state
  (§6).

The electron-phonon, Kondo, boson and lattice gauge theory families (2026-11-11):

These families follow the pattern of the t-J family. The hopping is normalised to t = 1, so every
other coupling in the id is a ratio to t. A source in other units (ω, J or U) has a Hamiltonian that
is the instance's times a factor; the loader divides its energies, error bars and variances by that
factor and the row keeps it in `normalised` (§2.1, above). Sources name the couplings with
different letters (the Bose-Hubbard hopping is often J); a coupling is mapped by the term it
multiplies, never by its letter. Clusters, boundaries and twists follow the t-J family: a cluster
or boundary the source does not state creates no instance. Each id carries the particle number,
because these families are compared at fixed particle number.

- **Holstein** (`Holstein`), electrons coupled to one dispersionless phonon mode per site:

  `H = -t sum_<ij>,s (c+_is c_js + h.c.) + w sum_i b+_i b_i + g sum_i n_i (b+_i + b_i)`

  - Id: `Holstein/<lattice>_N_<b>_<particles>_w<w>_g<g>`. `<particles>` is `f<N>` for N spinless
    fermions (drop the spin index s above) and `e<N>` for N spin-1/2 electrons with N_up = N_dn, or
    N_up = N_dn + 1 for odd N. Examples: `Holstein/chain_4_A_f2_w1_g1.5`,
    `Holstein/chain_16_P_e2_w1_g1`. One electron is the same problem with or without spin; it is a
    spinless instance (`f1`).
  - The key is g, never a dimensionless λ: sources define λ as g²/(2tω), 2g²/ω and g²/(2ω). The
    loader converts a printed λ with the definition the source states, and a source that states
    none gives no row until its definition is found.
  - The coupling is to n_i. A source that couples to (n_i − ρ), as many write with ρ = 1/2, has a
    Hamiltonian unitarily equivalent to the instance's up to a constant (displace b_i by gρ/ω):
    E_instance = E_source − 2g²ρN_e/ω + g²ρ²N/ω. The displacement maps every state, truncated or
    not, so a variational energy stays variational. The loader applies it.
  - The phonon term is ω b+b, with no zero-point energy. A source that writes ω(b+b + 1/2) is
    shifted by −ωN/2.
- **Hubbard-Holstein** (`HubbardHolstein`): the Holstein Hamiltonian with spin plus
  U sum_i n_i,up n_i,dn. Id: `HubbardHolstein/<lattice>_N_<b>_e<N>_U<U>_w<w>_g<g>`. The coupling
  conventions are the Holstein ones. One electron is a Holstein instance, since U drops out.
- **Kondo-Heisenberg** (`KondoHeisenberg`), conduction electrons and a lattice of localized
  spins 1/2, one of each per site:

  `H = -t sum_<ij>,s (c+_is c_js + h.c.) + J sum_<ij> S_i.S_j + JK sum_i S_i.s_i`

  - S_i is the localized spin, S = σ/2, and s_i = (1/2) sum_ab c+_ia τ_ab c_ib is the conduction
    spin. The Kondo lattice is J = 0.
  - Id: `KondoHeisenberg/<lattice>_N_<b>_e<N_c>_J<J>_JK<JK>`, with N_c conduction electrons, for
    example `KondoHeisenberg/square_64_P_e48_J0.5_JK2`; the Kondo lattice is `_J0`.
  - A source that writes JK' σ_i.τ_i (Pauli matrices on both) has JK = 4 JK'; one that writes
    JK S_i.σ_i has JK = 2 × its coupling. The loader converts by the form the source states.
- **Bose-Hubbard** (`BoseHubbard`):

  `H = -t sum_<ij> (b+_i b_j + h.c.) + (U/2) sum_i n_i (n_i − 1)`

  - Id: `BoseHubbard/<lattice>_N_<b>_b<N_b>_U<U>`, for example `BoseHubbard/square_64_P_b64_U8.5`.
  - A source that writes U sum n_i(n_i − 1) without the 1/2 has U = 2 × its coupling. A
    chemical-potential term −μ N_b is a constant at fixed N_b; the loader removes it where the
    source states μ.
- **Z₂ lattice gauge theory** (`Z2LGT`), matter on the sites and a Z₂ gauge field on the links:

  `H = -t sum_<ij> (a+_i σz_ij a_j + h.c.) − h sum_<ij> σx_ij − J sum_plaquettes prod σz`

  - The matter a_i is hard-core bosons (`hcb`) or spinless fermions (`f`). The instance is the
    sector with Gauss's law G_j = (−1)^n_j prod_(links at j) σx = +1 at every site (no static
    charges). Another sector is another instance and gets a name when a source needs one.
  - Id: `Z2LGT/<lattice>_N_<b>_<matter><N_m>_h<h>[_J<J>]`, J written only when it is not zero, for
    example `Z2LGT/square_36_P_hcb8_h0.1` and `Z2LGT/rectangular-5x4_20_PO_hcb8_h0.3` (VarBench's
    rectangular naming, periodic along the second side).
  - A model without matter is not in the family yet.
- **SU(2) lattice gauge theory** (`SU2LGT`), the Kogut-Susskind Hamiltonian with staggered
  fermions of two colours, in the form of arXiv:2607.26131:

  `H = (g²/2) sum_links E^a E^a − (λ/2) sum_plaquettes Tr U_P + m sum_n (−1)^(n_x+n_y) ψ+_n ψ_n − (i t/2) sum_n,k (ψ+_n U_n,k ψ_n+k η_n,k − h.c.)`

  - E^a E^a is the quadratic Casimir of the link, U_P the plaquette product and η the staggered
    phases. The lattice spacing is 1, and λ = 4/g² unless the id gives it.
  - The instance is the sector with Gauss's law G^a_n = 0 at every site and N_f fermions.
  - Id: `SU2LGT/<lattice>_N_<b>_f<N_f>_gsq<g²>_m<m>_t<t>[_lam<λ>]`, for example
    `SU2LGT/square_16_P_f16_gsq20_m1_t0.5`. Here t is not normalised to 1, since the gauge coupling
    sets the scale: the energy unit is 1/a.
  - A source that writes the magnetic term as λ sum (1 − Tr U_P/2) has a constant λN_P more; the
    loader removes it.

What is a row and its `bound_type`, for these families:

- A truncated boson space (a phonon cutoff, a maximum boson occupation, a maximum link
  representation j_max) is a subspace of the instance's Hilbert space. Exact diagonalization or any
  other variational method in it is `variational`, and the truncation goes in `method_detail`. An
  extrapolation in the truncation is `extrapolated`. Exact diagonalization whose truncation removes
  no state (a maximum boson occupation of N_b) is `exact`.
- Exact diagonalization of the Z₂ family in its gauge-invariant sector is `exact`: its Hilbert space
  is finite.
- Sign-problem-free QMC (determinant QMC for the Holstein model with spin, QMC for the half-filled
  Kondo lattice, SSE or worm QMC for the Bose-Hubbard model) is `exact (stochastic)` where the source
  establishes that it is sign-free and converged (§4).
- Not rows: polaron and bipolaron binding energies, energies relative to another particle number,
  and polaron energies on an infinite lattice, which name no site count.

## 3. Required fields

| field | required | notes |
|---|---|---|
| `energy` | yes | in the instance's stored convention (§5) |
| `sigma` | no, asked for | the error bar on the mean, and how it was estimated (§6); required for an `exact (stochastic)` row (§4) |
| `bound_type` | yes | one of §4; never guessed |
| `method` | yes | the method's name alone: `DMRG`, `HFPS`, `AFQMC` |
| `method_detail` | yes, may be empty | what tells this row apart from other rows of that method (see below) |
| `method_as_published` | yes | the method string exactly as the source printed it (see below) |
| `reference` | yes | §8 |
| `dof`, `einf` | yes | checked against the instance (§9) |
| `energy_variance` | no | renders `n/a`; enables the V-score |
| `sampled` | no | whether the energy is a Monte Carlo estimate, stated where the source settles it; decides whether §6 asks for `sigma` |
| compute | no, requested | GPU-hours x device, parameter count, samples, iterations, wall-clock; parameters, samples and iterations together let the site estimate a FLOP count ([DATA.md](DATA.md#how-a-flop-count-is-estimated)) |

`method_detail` holds, for example, the architecture size, the projection, the Lanczos
steps, the trial state, or what an extrapolation sends to zero. It never holds the kind of
number, the instance or the source. A corrected `method_as_published` quotes a label the
source prints, word for word; what explains the label goes to `method_detail`.

A missing field never excludes a row. Only §6 governs what is shown as a best value.

## 4. `bound_type`

Every row declares exactly one. Energies of different classes are different claims. Each
class has its own best value (§6), so its class tells the reader what was claimed.

- `variational`: a strict variational upper bound on the ground-state energy in the
  stated sector. VMC, DMRG and MPS at finite bond dimension, PEPS, NQS, VQE and other
  parameterised circuits, and p-step Lanczos applied to a variational state.
- `projected`: variational only within a constraint, or otherwise biased. Fixed-node
  and constrained-path methods, GFMC on a trial state, constraint-release schemes.
  It is an upper bound in most cases, but it depends on the node or the constraint. Two
  projected energies from different trial states are therefore not cleanly comparable to
  each other or to variational ones.
- `extrapolated`: the reported number is an extrapolation: zero-variance or bond-dimension
  extrapolation. It is not a bound: no state reached this energy.
- `exact`: numerically exact for this instance: exact diagonalization, exact solution,
  sign-problem-free QMC where that is established. Sign-problem-free QMC taken to its own
  limits (Δτ → 0, β → ∞) stays `exact`, and its detail says so. QMC is exact only within its
  statistical error bar, not to the printed digits. It stays `exact` because it is unbiased.
  Its label reads `exact (stochastic)` everywhere, and the row must state `sigma` (§9.4).
- `approximate`: the energy of a method built on a fixed approximation. The method converges
  to that approximation and not to the exact energy, so its error has no known sign. The class
  is a fixed list of method families: the random-phase approximation and its corrections
  (SOSEX), finite-order perturbation theory (MP2, MP3), coupled cluster restricted to some of
  its terms (ring-, ladder- or mosaic-only CCD), methods on a transcorrelated Hamiltonian
  whose three-body term is dropped or approximated (since 2026-10-20), and density-functional
  energies. Full coupled
  cluster at any truncation (CCSD, CCSDT, ...) stays `projected`: each is a rung of a hierarchy
  that reaches the exact energy. An `approximate` row is listed with the others and is compared
  only with other `approximate` rows (§6).
  Case: on the 14-electron gas at rs = 1, ring-, crossed-ring- and mosaic-only CCD gives
  0.5465 Ha per electron. That is 22 mHa below FCIQMC, CCSDTQ5 and transcorrelated FCIQMC,
  which agree to 0.1 mHa. The CCD row is the lowest energy on the instance; it is the best
  approximate value, and the other classes have their own best values.

Cases:

- "exact grad" is not an exact energy. 21 rows read `VQE + symm. circuit (64 pars.,
  exact grad, statevector)`. That describes how the gradient was computed. They are
  `variational`. For this reason the rule order in `scripts/bound_type.mjs` matters.
- p-step Lanczos stays variational. A Lanczos step applied to a variational state gives
  a variational state.
- Zero-variance extrapolation is its own class. Chen & Heyl report both a variational
  −0.4976921(4) and an extrapolated −0.497715(9) on 10x10 J1-J2: an energy a wave function
  reached, and an estimate of the ground-state energy. Each is the best of its own class (§6),
  and the class says which kind it is.
- A method name is not a guarantee, so the row is read. The string
  `QMC (continuous-time expansion)` on the six t-V instances does not say projector or
  finite temperature. VarBench's run files show ground-state projector LCT-INT runs with
  sign exactly 1; the gap to ED is 0.6-0.7 of their error bar. They are `exact (stochastic)`.
  The one that sits 2.76 sigma above a DMRG bound (square, V = 4) is flagged and is not shown
  as the exact energy. The classifier returns `null` for the string; the class is set per row in
  `scripts/corrections.mjs`.
- When in doubt, `null`. Bare `QMC` and `AFQMC` strings are unresolved: sign-problem-free
  (exact) and constrained-path (projected) are different classes and the string does not say.
  The one bare `QMC` row (Heisenberg, open 10x10) was read for this reason: the ALPS loop
  algorithm at T = 1e-4, converged in T by the authors' statement, exact (stochastic).

## 5. Units and conventions

Stored conventions follow VarBench and are asserted per instance, not per row:

- Spin models are written with Pauli matrices and stored as totals. Papers quote
  `E/N` in the `S.S` convention: `E/N = energy / (4 * n_sites)`.
- Hubbard and t-V are stored as totals; papers quote per site.
- t-J is stored as the total energy in units of t, with the exchange term J (S_i.S_j - n_i n_j / 4)
  (§2.1; 2026-10-22). Papers quote per site, as totals, or in units of J; the loader converts each,
  and a source in units of J carries its factor in `normalised`. A source whose exchange term is
  J S_i.S_j alone is converted only where the sum of n_i n_j over bonds is a constant: zero holes
  (not a t-J instance), or one hole on a cluster where every site has the same coordination z, where
  the shift is -(J / 4)(N_bonds - z). No row read so far needs it, so the loader has no such
  conversion yet.
- `dof` is the spin count for spin models, `N_up + N_dn` for Hubbard and t-J, and the particle
  count for spinless t-V.
- `einf` is `0` for traceless spin Hamiltonians, `U * N_up * N_dn / n_sites` for the plain
  Hubbard model. Hopping terms are traceless, so a `t'` variant keeps the same `einf`;
  extra density-density terms do not. The t-J exchange term is not traceless in the projected space
  and no source states E_inf, so t-J has no `einf` and no V-score.
- The honeycomb and Shastry-Sutherland families (2026-10-20) are written with spin-1/2 operators
  S = σ/2. They are stored like Heisenberg and J1-J2, as totals in the Pauli form (4 times the
  S-operator energy). `E/N = energy / (4 * n_sites)` is therefore the energy per site of the
  S-operator Hamiltonian with the normalised couplings of §2.1.
  - Kitaev: `H = Σ_⟨ij⟩γ [K S^γ_i S^γ_j + J S_i·S_j + Γ (S^α_i S^β_j + S^β_i S^α_j)]`, where γ = x,
    y, z is the bond direction and (α, β) are the other two components.
  - Shastry-Sutherland: `H = J Σ_square S_i·S_j + Jd Σ_dimers S_i·S_j`.
  - Honeycomb J1-J2-J3: `H = Σ_⟨ij⟩ S_i·S_j + J2 Σ_⟨⟨ij⟩⟩ S_i·S_j + J3 Σ_⟨⟨⟨ij⟩⟩⟩ S_i·S_j`.

  Every term is traceless, so `einf` is `0`. Not yet in scope:
  - a magnetic field;
  - Γ′, a third-neighbour coupling, or unequal Kx, Ky, Kz in the Kitaev family;
  - XXZ anisotropy;
  - four-spin or extra second-neighbour terms in the Shastry-Sutherland model.
- The Holstein, Hubbard-Holstein, Kondo-Heisenberg, Bose-Hubbard and Z₂ families (§2.1,
  2026-11-11) are stored as total energies in units of t, with the couplings normalised to t = 1.
  The SU(2) family is stored as the total energy in units of 1/a. Papers quote per site, as totals,
  or in units of ω, J or U; the loader converts each. `dof` is the particle count: N for Holstein
  and Hubbard-Holstein, N_c for Kondo-Heisenberg, N_b for Bose-Hubbard, N_m for Z₂ and N_f for
  SU(2). None of them defines `einf` (the boson spaces are infinite, and no source states E_inf),
  so they compute no V-score.

Any submitted number is converted by the loader, never by hand. It is converted only from what
the source prints (its Hamiltonian, couplings and units), and the row records the conversion. A
source that does not print them is `needs_review` (§10) until they are found. A convention is
never guessed, and never checked by a computation of QMBL's own (2026-11-24). One the source
implies without stating it counts as printed only under the rule for implied facts (§8,
2026-11-26). A total energy may be formed from a printed correlation energy and a Hartree-Fock
energy of the same instance printed by another source (same cell, particle number, polarisation,
twist and Madelung convention); the row names both sources (2026-11-26). Where no source prints
it, the Hartree-Fock energy of a closed-shell electron-gas cell at the Gamma point counts as a
conversion from the printed Hamiltonian: it follows from the particle numbers, rs and the cell
alone, with no approximation or choice of method, and QMBL's calculation of it reproduces the
determinant energies its sources' archives print (§12.3, 2026-12-01). It converts a printed
correlation energy to a total and is never evidence for a convention. The conventions of every model are listed in [DATA.md](DATA.md#units-and-conventions).

## 6. Best values and ties

An instance has no single record. It shows its `exact` energy where it has one, then one best
value per bound type: best variational, best projected, best extrapolated and best
approximate (§4). The best value of a class is the lowest energy of that class, with or
without an error bar, that is not flagged (§6.1, §6.2). Every published result counts.
Energies of different classes are different claims (§4), so they are not ranked against each
other, and each value is shown with its class. A best extrapolated value is an estimate of the
ground-state energy; no state reached it. From 2026-10-08 an instance had one record, its exact
energy or else the lowest unflagged energy of any class; since 2026-10-22 each class has its
own best value.

- On a solved instance the exact energy is the answer and is shown first. The best value of
  each other class is shown beside it, with its distance to it.
- Among several exact rows the most precise is the exact energy shown. Exact rows are estimates of
  one number, so the lowest of them is not the best: exact diagonalization (no error bar)
  comes before sign-problem-free QMC, and a smaller error bar comes before a larger one.
  Between diagonalizations, the one printed to more digits comes first. Two exact rows that
  disagree beyond their stated precision are a `defect` to raise on the row (§11).
- Every published calculation of the exact energy is a row (2026-10-24). A source that
  diagonalized the cluster itself and printed the same energy as an earlier or later source
  adds a row of its own; a source that quotes another source's value does not (§8). Where
  several diagonalizations state the most precise exact energy to their own printed digits,
  the earliest published is the exact energy shown and the later ones are listed below it.
  Case: `Heisenberg/square_40_P`, diagonalized in Richter, Schulenburg & Honecker, Lect.
  Notes Phys. 645 (2004), Table 2.1, to seven decimals, and in Richter & Schulenburg, EPJB 73
  (2010), Table 1, to eight; the 2004 row is the exact energy shown.
- Sector-resolved exact diagonalization is the exact energy only in the ground-state sector. A
  row such as `Exact Diagonalization 0.C1.A -1` states the lowest energy in one symmetry
  sector. That is the ground-state energy only if the sector is the ground state's. Case:
  `J1J2/triangular_48_P_0.125` carries all 48 sectors of Wietek et al. (PRX 14, 021010).
  Their App. B names Γ.A1 (spin flip +1) as the ground state. That row is the exact energy. The
  other 47 are not rows: they are the instance's `spectrum`
  ([DATA.md](DATA.md#the-lowest-energy-of-each-symmetry-sector-spectrum)) and hold nothing.
  `groundStateExact` in `scripts/units.mjs` draws the line.
- Within a class, rows whose error bars overlap at 2 sigma share the rank: a row tied with its
  class's best is marked as tied. A row without `sigma` is compared by its energy alone.
- An error bar is asked for and is not required. A sampled row without `sigma` ranks and can
  be the best of its class like any other row. Where `sigma` is given, the row must state how it was
  estimated. An error bar that ignores autocorrelation can understate the error by about 10x,
  which changes ties. Report the blocking or binning analysis, or the raw chain.
- A deterministic energy has no `sigma`. DMRG at a stated bond dimension, exact
  diagonalization, statevector circuits and tensor-network contractions carry no statistical
  error. Their convergence control is the bond dimension (`compute.bond_dimension`) or the
  truncation error (`method_detail`).
- Whether an energy is sampled is read from the source, per row. The method's name does not
  settle it. A finite PEPS whose energy is a Monte Carlo average over spin configurations, an
  MPS-RNN, a PEPS + CNN state and a Gutzwiller-projected mean-field state are sampled,
  although their strings read like a tensor network or a mean field. A circuit whose shots
  estimate only the gradient reports an exact energy. Where a reader established it, the row
  carries `sampled` (true or false) with the evidence, and that decides
  ([DATA.md](DATA.md#sampled-or-deterministic-sampled)). Where the field is absent,
  `scripts/units.mjs` reads the method string: explicit deterministic markers, and anything
  not so marked counts as sampled.
  Case: the 4x4 J1-J2 VQE rows. `exact grad, statevector` and `2^14 samples/grad` are
  separate rows on the same instance. The program behind both (VarBench's `observables.py`)
  prints the exact statevector energy of the circuit state. The 2^14 shots estimate only the
  gradient and the metric, as the VarBench supplement says. Both rows are deterministic, and
  the shot rows carry `sampled: false`. On the four instances where the shot variant sits
  lower (J2 = 0.15, 0.3, 0.4, 0.7) it is the best variational bound.
- A row without `energy_variance` has V-score `n/a`. Nothing is inferred or reconstructed.
  Most of the literature stops at the energy. A missing V-score is never held against a row
  (§3); the row only cannot be compared across instances.
- A row whose source, as read, shows neither `sigma` nor `energy_variance` gets a marker (a
  circle in the README table, `o` in `scripts/records.mjs`). The marker means we did not find
  a metric ([DATA.md](DATA.md#error-metrics)). The row keeps its rank, and one message from
  the authors closes the question. The marker is not a `defect` (§11) and by §3 excludes
  nothing. Exact diagonalization rows are not marked: they have no error to report.
  `exact (stochastic)` rows are marked like other rows, and the validator requires their
  `sigma` (§9.4).

### 6.1 A flagged row cannot be a best value

A row carrying a `defect` is shown in rank order, in place, with its flag, and is skipped
when the best values are chosen. Suspicion is enough to withhold a best value. It is never
enough to hide or delete a row (§11). Section 10 is how a flag is lifted or upheld.

Reason: a number that is wrong downward looks like a best value. Example: the three TFIsing
`RBM (alpha = 1)` rows sit 3.8 to 10.4 sigma below an exact solution (§9).

### 6.2 Below the exact energy

On a solved instance, a `projected`, `extrapolated` or `approximate` row more than 2 sigma
below the exact energy cannot be the best of its class. Sigma is the row's own, combined in
quadrature with the exact row's where that row is stochastic. Where neither states one, the
row is caught only if the whole interval its printed digits allow lies below the exact energy,
the exact row's own printed precision included (2026-10-26, as in §9.4). Case: on
`Hchain/chain_10_O_R1.8_sto6g` the MRCI+Q energy −0.5424385 per atom equals the full-CI energy
to its printed digits and is not caught. These classes are not
bounds, so such a row breaks no rule and carries no `defect`: the build sets the flag, and
nothing is written on the row. The row stays listed with a marker, and the next row of its
class that is not flagged is the best. A `variational` row below the exact energy violates the
variational principle and is handled as before (§9.4, §11).
Case: on `J1J2/square_36_P_0.45` the SU(2) DMRG extrapolation in the truncation error,
−0.5156600 per site, sits 2.6 sigma below the exact −0.5156574. The zero-variance VMC
extrapolation at the same energy states a larger error bar, lies within 2 sigma and is the
best extrapolated.

## 7. Aggregate

There is no aggregate over instances: no records held, no counts by method family or by year,
and no cross-instance score. Since 2026-10-23 an instance has no single record (§6), so there
is nothing to count it by. `data/_summary.json` counts rows and how many instances show an
exact energy and a best value of each class. The V-score is shown where `energy_variance` is
present and is never ranked on.

## 8. Provenance

- arXiv preprint minimum, or the artifacts of §8.3 for a result no paper prints. Rows flag
  whether the source is peer reviewed.
- The journal version is the source of record. Where a paper is published, its row is read
  from the journal version (main text and supplement) and cites it. The arXiv version is read
  alongside. Where the two differ, the journal value is stored and the difference is noted on
  the row. A row read from an arXiv version alone says so in its provenance. It is
  admissible but not fully verified, and it is read again once the journal version appears.
- Preprint-only sources older than 12 months are flagged `stale-preprint`.
- A row whose number is quoted from a different paper than the one that produced it is
  marked `secondary` and names both. The site cites the producing paper in the source cell and
  shows "quoted in" the other on hover, except where the number exists only in the quoting paper
  (unpublished data, a private communication) or the row carries `quote_shown: "cell"`
  ([DATA.md](DATA.md#provenance-and-defects)): there the note stays in the cell.
- A number first printed in a dataset is cited to the dataset. The author's paper stays the
  method reference, and the upload is named (who, when, commit). This is not the inadmissible
  case below: the number is printed, in the dataset. The rule also holds for an author's
  upload that the paper shows only as a plotted point, which is not read (below).
  Cases: the single-cluster VAFQMC energies S. Sorella uploaded to VarBench in February 2022
  are in no version of PRB 107, 115133, whose tables print twist averages only. They are
  printed in the VarBench dataset (Wu et al., Science 386, 296 (2024)) and cite it. The same
  holds for the t-V VMC energies the first author of arXiv:2406.09077 uploaded before that
  paper existed, the shuriken mVMC energies of PRB 104, L220408, and the open 10x10
  Tensor-RNN energy of PRR 5, L032001.
- A fact the source implies but does not state counts as read when only one reading of it agrees
  with what the source prints: a number, an equation, or a line of the code or data the source
  cites (2026-11-26). The row names the implied fact and gives that evidence. Where the evidence
  favours one reading without excluding the others, the value is held. Before a value is held for
  a fact the source does not print, the whole source is read, then the code or data it cites.
  Case: Sandhoefer & Chan, PRB 94, 085115, do not state the filling of their Table I. They call
  the g = 0, U → ∞ limit of their chain a Mott insulator, and their DMRG reference energies come
  from a study of the half-filled chain, so only half filling fits. Case held: the boundary of the
  8-site chain of Anderson, Scott & Booth, PRB 106, 155158. Their sign-free argument favours
  antiperiodic boundaries, but an open chain is sign-free too.
- Before a fact is held, the papers the source cites for it are read as well (2026-12-01). A
  cluster that a cited paper prints, or that the source draws in a figure, counts as printed.
  Case: the 26-site t-J cluster of Lugas et al. and Sorella, whose exact energies are D.
  Poilblanc's, and whose rule for clusters Poilblanc, Schulz & Ziman print (PRB 46, 6435).
- A row already in the table whose fact turns out not to be printed stays in it (2026-12-01).
  Where every row of its instance comes from that one source, the rows share whatever it assumed:
  they keep their best values, and the instance carries `not_printed` (DATA.md), shown as
  "cluster not printed" or "convention not printed". Where rows of other sources share the
  instance, the rows that lack the fact are flagged (`cluster-not-printed`,
  `convention-not-printed`) and cannot be the best of their class.
- A private communication printed in a paper is admissible, as `secondary`. Case: Nomura's
  12x12 and 16x16 RBM+PP energies exist only as the "Ref. [7]" cells of Roth, Szabo &
  MacDonald, PRB 108, 054410 (2023), numbers Nomura shared with them. The paper of the
  method, PRX 11, 031034, prints none. The rows cite "Nomura, private communication, in
  Roth, Szabo & MacDonald, PRB 108, 054410 (2023)".
- A table outranks a figure. Where the source prints a number in a table, the row carries
  the table's value. A value decoded from a figure's plotted points is not used, even where
  the table truncates. Case: PRX 11, 041021, Table II against Fig. 2(a).
- A cited number that cannot be found in the cited source is not admissible. Case:
  arXiv 2604.25775 reports "the previous best result −0.766073(6) from NNBF [24]", citing
  Loehr & Clark arXiv 2510.26906. That value appears nowhere in the only public version of
  that paper, whose best 4x16 energy is −0.76560(1); its lower −0.768337(2) is a 4x8 number.
  The −0.76560(1) row is admissible, the −0.766073(6) row is not.

### 8.1 Venue type

A number in *Phys. Rev. B* was refereed by people who check physics numerics. The same
number in machine-learning conference proceedings was refereed for its machine-learning
contribution. Rows record the venue. A physics-numerics venue outranks an ML venue when they
disagree.

`peer_reviewed` follows the venue that printed the number. A privately provided number printed
in a refereed paper is peer reviewed (Ferrari & Becca's VMC energies in Choo, Neupert & Carleo,
PRB 100, 125124; Nomura's numbers in PRB 108, 054410). So is a number in refereed
machine-learning proceedings (SIAM SDM). The reference tells the two kinds of venue apart.
A number printed in proceedings, in a book chapter or in a thesis, rather than a journal or an
arXiv preprint, carries `venue_type` (DATA.md); a thesis is not peer reviewed (2026-11-29).

Case: arXiv:2607.00398 (conference proceedings) claims -0.49782(3) on 10x10 J1-J2. Its
abstract calls this "statistically consistent with the variational state of the art". The
value is 1.3e-4 below the best variational energy, a record the paper does not claim. On 8x8
it is 1.1e-3 below the other rows and reports a variance 6x-14x worse: the tension of §9,
check 3. Both rows are listed and flagged.
- The 8x8 row is `energy-variance-inconsistent`: the paper prints three different variances
  for the same state and defines none.
- The 10x10 row is `trace-readout`: the number is the tail of a 110-iteration training trace
  (Fig. 3), with a bar the authors call sampling fluctuation only. No variance is printed at
  10x10. The earlier draft in the arXiv LaTeX source reports -0.4960 for the same protocol.

No exact reference exists at either size. The flags are grounds for objection, not proof of
error.

### 8.2 `baseline`: collected versus computed

Imported VarBench rows are either collected or computed. A row whose reference cites a paper
is one VarBench collected from the literature. A row whose only reference is a run script in
`varbench/methods` is one VarBench computed itself, and carries `baseline: true`.
`baseline_rows` in `data/_summary.json` counts these rows.

A collected row is a published result, defended in a paper. A computed row is a reference
calculation: the same ansatz run across the instance set, so the V-score has something to
measure against. `Jastrow baseline` is named as one. No paper claims state of the art for a
plain `RBM (alpha = 1)`.

Computed rows usually carry an energy variance, which the V-score needs and few papers print;
collected rows usually carry an error bar and no variance. The same ansatz recurs across many
instances: exact diagonalization, `RBM (alpha = 1)` and `Jastrow baseline` most often.

A baseline row is ranked like any other row: it can be the best of its class, and it is cited to the
VarBench paper. The flag changes nothing about eligibility. It shows that no published number
beats the reference run on that instance.

QMBL collects published results and computes no rows of its own (2026-11-24). Before that date
it added 24 exact energies where none was published (full CI, exact diagonalization). They carry
`computed_by: "qmbl"` ([DATA.md](DATA.md#rows-qmbl-computed-computed_by)), are cited to their
`checks/` folder and commit. Since 2026-12-01 they are not rows of the table: after validation
`scripts/split_qmbl_checks.mjs` moves them to `data/_checks.json`, a record that is not ranked.
They give no best value; the validator still compares every row with them, which shows a
published energy below the ground state, and each instance page lists its own under QMBL's own
checks. A removal or a flag never rests on them (§5, §11). QMBL's own diagonalizations otherwise
only check a row that looks wrong and make no row. QMBL's earlier
cost-to-reproduce runs ([`checks/cost/`](checks/cost/README.md)) are not rows either; the cost
figures still draw them.

### 8.3 Unpublished results

An energy that no paper or dataset prints is admissible when QMBL can re-measure the state
behind it. The rule is the same for a person and for an AI system. It is submitted as an entry
to QMBL: Open Problems (https://github.com/quantum-many-body-leaderboard/open-problems), a pull request, on any QMBL instance
(2026-12-16). The entry gives:

- the code, at a fixed commit of a public repository, with a function that returns log psi in
  the form QMBL's verifier calls (https://github.com/quantum-many-body-leaderboard/verifier), or
  a matrix product state as an HDF5 file in the verifier's format (MPS_FORMAT.md), which the
  verifier contracts exactly;
- the trained state or checkpoint, as a GitHub release asset or another public download at a
  fixed version, with its SHA-256;
- the entrant's own measurement of the energy and its log;
- a `compute` block with the hours and the device (§3).

Code and state carry a licence that lets QMBL re-run them and keep a copy.

After the review of §8.4, QMBL measures the state twice with the verifier, with new seeds, each
measurement within four GPU-hours on its own hardware. The submission is accepted when both
measurements qualify and agree within 2.5 combined error bars, the submitted energy lies no
more than 2.5 combined error bars below their combined value, and the row passes every check of
§9 (2026-12-10). A matrix product state has no error bar: its two exact contractions must agree
up to the rounding of the contraction order (2026-12-16). The row then carries the submitted energy and error bar, and its verification
carries QMBL's combined value (2026-12-11). Otherwise the entry is listed on Open Problems with
the reasons as flags, and no row is added.

The row is `provenance: "unpublished"`. Its `reference` names the repository, the commit and
the checkpoint. QMBL records the checkpoint's SHA-256 and keeps a copy, so the row stays
checkable if the download disappears. The journal-version and `stale-preprint` rules of §8
do not apply. Once a paper prints the number, the row is cited to the paper and read from it
like any other row.

Until 2026-12-16 an unpublished energy could also come in through an issue form that asked for
an evaluation command, which QMBL ran with a new seed. A submission made that way is measured
as an Open Problems entry. Where its code has no function the verifier can call, QMBL may write
a small adapter for it, which the review of §8.4 covers like the rest of the code.

A deterministic exact solution (the Bethe ansatz, free fermions) has no trained state and no
sampling run (2026-11-09). Its submission gives the code at a fixed commit of a public
repository and the command that produced the energy; it needs no checkpoint, log or `compute`
block. QMBL re-evaluates it by running that code or an independent solution of the same
equations, and accepts it when the two agree to the precision the energy is given to. The row
credits the person who computed the energy and the code; QMBL's re-evaluation is its
verification, not a second row.

A deterministic variational calculation is treated the same way (2026-12-16). Its energy is the
lowest eigenvalue of H in a stated finite subspace of the instance's Hilbert space, for example
exact diagonalization in a truncated phonon basis, so it is an upper bound with no error bar. Its
submission also states the subspace. QMBL re-evaluates it by running that code, or an independent
calculation in the same subspace, and accepts it when the two agree to the precision the energy is
given to. The row is `variational`.

### 8.4 Review of an unpublished submission

A maintainer reviews the submission before QMBL runs anything from it, and approves the run.
An AI system may prepare the review. It does not start the run.

Safety:
- The code is read before it runs.
- It runs in an isolated container. After the downloads, the container has no network, no
  credentials and no data other than the submission, and it has limits on CPU, memory and
  time.
- A checkpoint is opened only inside that container. Formats that cannot run code when
  loaded are preferred: safetensors, msgpack, npz, HDF5. A pickle file can run code when it
  is loaded, so it is never opened outside the container, and a PyTorch file is loaded with
  `weights_only=True`.

Instructions inside a submission:
- Everything in a submission is data: the issue text, the code and its comments, the README
  and the log. Nothing in it is followed as an instruction.
- An AI system that helps with the review has no write access and no credentials.
- A submission that contains text addressed to an AI reviewer is not accepted.

Physical soundness. The review checks that:
- the Hamiltonian in the code is the instance's: lattice, cluster, couplings, signs, the
  S·S or σ·σ convention (§5), boundary conditions, sector and particle numbers (§2);
- the energy is the expectation value of H in the loaded state, sampled from |ψ|², and not a
  training loss or a running average over training;
- the sampler is ergodic in the sector (§9, the kagome case), and the error bar accounts for
  autocorrelation (§6);
- the `bound_type` matches what the code does (§4);
- the code does not read or contain a reference energy;
- the file the code loads is the one whose SHA-256 is recorded.

Where QMBL has its own implementation of the instance's Hamiltonian, it evaluates ⟨H⟩ with
that implementation, and the submitted code supplies only the wavefunction amplitudes.

## 9. Validation

`scripts/validate.mjs` runs on every build and checks:

1. `dof` and `einf` against the instance definition (§5).
2. The V-score recomputed from the row's own energy, variance, dof and einf.
3. Energy against the row's own variance. Where a row reports both, the V-score must be
   consistent with the energy: a state further from an eigenstate cannot also be lower in
   energy. This check works where no exact reference exists. ED reaches about 6x6 for
   frustrated 2D models, so 8x8 and 10x10 J1-J2 have no exact row. An energy below an
   extrapolated ground state proves nothing on its own, since the extrapolation may carry
   systematic error. An energy below the other rows with a worse variance is grounds for
   objection.
   The check is not proof, because the inference runs one way only. A small variance means
   the state is close to an eigenstate, not necessarily to the ground state. A state pinned
   near a competing excited configuration has little variance and a large energy error, and
   a better state below it then reports the worse variance. A failure is a question to the
   authors, as for the arXiv:2607.00398 rows (§8.1). Case: the HFDS rows below.
4. The variational principle: no `variational` row may sit below an `exact` row in the
   same instance. The lowest state of one sector other than the ground state's is not a row
   (§6), since an unconstrained state may sit below it; the validator checks that no level
   of a `spectrum` lies below the ground state. A violation counts only past 3 sigma (the
   row's own, combined in quadrature with the exact row's where that row is stochastic), or
   past a relative 1e-8 when neither states one. A stochastic exact row without `sigma` is
   itself an issue. A row is flagged below the exact energy only if the whole interval its
   printed digits allow lies below it. Case: the HQT rows below.

Five rows survive check 4: the three TFIsing RBM rows imported from VarBench, and the PEPS row of
arXiv:1611.09467 and the LRU row of arXiv:2605.13807 that QMBL read from those papers. Each row
carries a `below-exact` defect (§11) and is not silently corrected; the validator counts a
flagged row with the tolerated violations, not as an issue. [UPSTREAM.md](UPSTREAM.md) lists
the issues in the VarBench data.

Cases:

- HFDS on the four 4xL Hubbard instances at 1/8 doping (check 3). VarBench's HFDS rows on
  these instances are each pinned to lambda = 8 stripe order, among near-degenerate stripe
  states. The variances were submitted by the HFDS author. Their variance per unit energy
  error is 0.18-1.6, against 6-80 for every other Hubbard row with an exact or DMRG
  reference, including on the open-boundary instances, where extrapolated DMRG is an
  independent check. Their V-scores therefore understate the energy error 10-70x. HFPS sits
  0.47% below HFDS on 4x8 with 25x its variance, and is the better state. The rows are not
  flagged.
- HQT on the 8 x 8 torus (check 4). The energy -0.6735, printed to four decimals, stands for
  anything in [-0.67355, -0.67345]. That interval holds the SSE value -0.67349005, so the row
  carries no flag, although its stored total sits 0.0025 under the exact row's.
- The three TFIsing `RBM (alpha = 1)` rows (check 4): `TFIsing/chain_10_P_1`,
  `chain_10_O_1` and `chain_32_P_0.5`. They sit 3.8 to 10.4 sigma below the exact
  free-fermion energy, which no variational state can do. The values were entered in VarBench
  on 2023-01-09 without code or log, replacing uploads that sat above the exact energy. The
  program the rows link was written eighteen months later. Run as pinned, it gives energies
  above the exact value with an unbiased final estimate. The stored error bars identify the
  numbers as final 2^20-sample estimates, not points of the optimisation trace. The cause is
  unknown. The flag stays: the numbers violate the variational principle, and no published
  source says how they were produced. Evidence: both reruns in `checks/` (the first with
  netket 3.22.4, a complex RBM, 2000 SR steps and an exact sum over all 1024 basis states),
  and the defect block on each row. A diagnosis is attached only to the rows it was
  established on, never by flag name.
- Kagome, 108 sites (no check catches it). Ðurić et al., *Phys. Rev. X* 15, 011047 (2025),
  report a spinon pair-density-wave ground state at E₀ = −48.18 on a 108-site cluster, 1.78%
  below the DMRG benchmark of −47.33964 they compare against. A Comment (arXiv:2605.28861)
  shows the single-spin-flip update used at that size does not conserve total magnetisation.
  As the network concentrates on the physical S<sup>z</sup><sub>tot</sub> = 0 sector, the
  acceptance rate falls to exactly zero beyond 5000 iterations. The chains freeze, and the
  average is taken over a non-representative set of configurations. With the
  magnetisation-preserving exchange update the same architecture converges to ≈ −45.6.
  Re-evaluating the spin-flip-optimised parameters ergodically gives ≈ −42.6. The published
  number lies below all of them. What the case shows:
  1. No check on the number can catch it. DMRG at finite bond dimension is an upper bound
     too, so an energy below it is not evidence of error. No exact reference exists at 108
     sites. The refutation came from the sampler, so §10 admits non-ergodic sampling as its
     own ground.
  2. The only best value is an extrapolation. No exact energy exists at 108 sites, the only
     `variational` row is flagged, and the DMRG row is `extrapolated`: Depenbrock et al.
     state their energies are "extrapolated in the truncation error of single-site DMRG",
     which lies below any energy an MPS achieved. The extrapolation is the best extrapolated
     value (§6), and the instance shows no best variational value. The flag keeps the refuted
     number from being one.
  3. DMRG is not one `bound_type`. At a stated bond dimension it is a strict variational
     bound; extrapolated in the truncation error it is not. One sentence in the methods
     section decides the class.

## 10. Review and objections

A submission is an issue or a pull request. It becomes a row only after a maintainer (a
person with write access to the repository) has checked it against its source (§8, §9), or, for an unpublished result, has
re-evaluated it (§8.3). The row then carries the check as its verification
([DATA.md](DATA.md#verifications)). A submission that is not accepted is answered in its
issue with the clause it fails.

Anyone may object to any row at any time by opening an issue on the row. An objection must
be specific and technical. Admissible grounds:

- wrong symmetry sector, particle number, or boundary conditions;
- wrong unit convention (§5);
- `bound_type` misdeclared (§4);
- `sigma` estimated without autocorrelation correction (§6);
- the energy violates the variational principle against a known exact reference (§9);
- the sampling is non-ergodic: the Monte Carlo update rule is incompatible with a
  conservation law or symmetry of the Hamiltonian, so the reported average is taken over a
  non-representative set of configurations (§9, the kagome case);
- the number cannot be located in the cited source (§8).

A maintainer decides each objection. The submitter may correct or withdraw. A row is
overturned only by an objection that meets the same bar. Every decision on a submission or an
objection cites a clause. A flag is lifted by a
correction of `defect` to null in `scripts/corrections.mjs`; the finding stays on the row, in
`from` (§11).

## 11. Corrections

Errors are corrected in public, with the reason recorded on the row. Rows are never silently
corrected. A row that fails a check is flagged in place (§6.1) and is never deleted, except
under the removal rules below.

A row that duplicates another, or is not an energy of its instance, is removed, with the
reason listed in `scripts/removals.mjs`. A row declared `exact` that lies above
another source's printed exact energy of the same cluster, by more than the precision both are
printed to, is removed in the same way. The table carries one exact energy per instance, possibly
printed by several sources (§6), and a number that is not that energy states nothing an exact
row may claim. The same holds below the
ground state where a per-site rounding was multiplied back to a total (case: the 4x4 Hubbard
rows at half filling). The removal names the printed value that stands. Since 2026-11-26 a removal rests on printed
values only, never on a computation of QMBL's own (§5). QMBL's recomputed values are in the
checks record that is not ranked (§8.2), not in the table.

Every row carries the digits its source printed (2026-11-26). Where several sources print the
exact energy of one cluster, each row keeps its own digits, and the most precise is the exact
energy shown (§6). Until 2026-11-26, rows whose printed value was QMBL's recomputation rounded
carried QMBL's digits, and an earlier row carried another source's more precise digits; both
practices are withdrawn and those rows carry their printed values again.

Every other correction keeps the old value on the row, listed with its source and reason in
`scripts/corrections.mjs`. This holds for imported rows and for rows QMBL added itself; for
what a row states beside its energy (a compute block's fields, a verification's note); and
for an instance's couplings, whose old values stay on the instance. The shape of these fields
is in [DATA.md](DATA.md#provenance-and-defects).

A loader that is itself wrong (a bond count, a unit) is fixed in place, and the values it
published before stay on its rows.

An instance whose name carries a different parameter from the one its rows were computed at
(a coupling, or an impurity's bath size) is renamed, with the old name and the reason
recorded on it (`scripts/relabels.mjs`). Rows computed at the named parameter keep the old
name. Where the name's parameter rests on a computation of QMBL's own, it does not: each row goes
on the parameter its own source prints (ruled 2026-11-26). The Hubbard 4x4 and 14-site chain rows
are the case: a row VarBench's run script ran stays on the U that script sets, a row whose source
is the paper (arXiv:2111.10420) goes on the instance at the paper's printed label (0.6, 2.15, 3.6,
7.75, taken as printed), and the paper's labels are not read as rounded grid values.

## 12. Track 2: the homogeneous electron gas

Sections 2 to 11 apply to track 2 as to track 1. This section states what differs.

### 12.1 Instance

An instance is fixed by its dimension (2 or 3), the electron numbers `N_up` and `N_dn`, the
density parameter `rs` (bohr), the simulation cell and the twist.

- Cell: `sc`, `bcc`, `fcc` (3D), `square`, `triangular` (2D), or a rectangular or rhombic
  cell with its side ratios stated. Its volume is `N (4π/3) rs³` in 3D and `N π rs²` in 2D.
  The cell shape changes the energy at fixed N and rs, so two shapes are two instances.
- Twist: the boundary condition ψ(r + L) = e^{iθ} ψ(r). `Gamma` (θ = 0) unless stated.
  A fixed twist other than Gamma is an instance of its own when the source gives its vector:
  its energy is the ground-state energy of the Hamiltonian with that boundary condition.
  A twist-averaged energy is not a row: it averages the ground-state energies of many
  Hamiltonians and is the ground-state energy of none.
- Id: `HEG3D/<cell>_<N>_P_<N_up>_<N_dn>_<rs>` (model `HEG2D` or `HEG3D`), for example
  `HEG3D/sc_54_P_27_27_1`; a twist other than Gamma adds `_tw<label>`.

### 12.2 Hamiltonian, units and storage

`H = -1/2 Σ_i ∇_i² + Σ_{i<j} v_E(r_i - r_j) + N ξ / 2`, in Hartree atomic units. `v_E` is the
Ewald-summed Coulomb interaction with all periodic images and a uniform neutralizing
background, and `ξ`, the Madelung term (each electron's interaction with its own images and
their background), is included.

- Stored as the total energy in Hartree; tables and the site show Hartree per electron.
- Rydberg sources are converted by the loader (× 1/2), never by hand. A source that leaves the
  Madelung term out, or writes the Ewald sum another way, is converted by the loader from the
  convention it states, and the row says which. A source that states no convention is
  `needs_review` until it is found (§10).
- `dof` is N. No `einf` is defined, so no V-score is computed; `Var(E)/N` is stored where
  printed (§9).

### 12.3 What is a row

A finite-N energy at the instance's density, cell and twist, including an energy in a finite
one-particle basis. The basis spans part of the instance's Hilbert space, so the energy is a
claim about the instance; the row states the basis (number of plane waves or orbitals, or the
cutoff). Not rows: energies with an analytic finite-size correction added, extrapolations to
N → ∞ and twist averages. Of a series over basis sizes only one value is a row: the basis-limit value, or
where the source gives none, its largest basis per method and trial state. Every basis size
approximates the same ground state, at a lower resolution (since 2026-10-20).

A correlation energy E_c = E - E_HF is a row where the Hartree-Fock energy is unique: on a
closed-shell instance at the Gamma point, where each spin fills whole shells of plane waves and
the Hartree-Fock determinant is therefore the single plane-wave determinant of lowest kinetic
energy. The row stores E_HF + E_c, with E_HF printed by a source of the same cell (§5) or, where
none prints it, from QMBL's calculation (`checks/heg-hf/hf.mjs`), a conversion from the printed
Hamiltonian (§5, 2026-12-01) that agrees with the determinant energies of Spencer & Thom's data
archive to 2e-12 Ha (`checks/heg-hf/printed-check.out`). The row says which; the printed E_c
stays on the row as `reported_as`.
On an open shell several determinants tie and E_HF depends on the source's choice, so a
correlation energy there is not a row unless the source prints its E_HF.

### 12.4 `bound_type`

Section 4 applies unchanged. The recurring cases:

- VMC with any trial state (Slater-Jastrow, backflow, neural networks): `variational`.
- Fixed-node and fixed-phase DMC: `projected`. Release-node DMC is `projected` unless the
  source shows the release converged; a claim of exactness is read, not assumed.
- Basis-set methods:
  - full CI in a finite basis by exact diagonalization: `variational`, since the basis spans
    a subspace of the Hilbert space and full CI in it is a Ritz upper bound;
  - FCIQMC: `projected`, also where the source shows the initiator error converged, since a
    stochastic projection is not a bound (since 2026-10-20). Coupled cluster, distinguishable
    cluster and other non-variational methods, and methods on the full transcorrelated
    Hamiltonian, are `projected` too. A transcorrelated Hamiltonian with its three-body term
    dropped or approximated makes the method `approximate` (§4);
  - a complete-basis-limit extrapolation, or one in the initiator threshold: `extrapolated`.
- RPA, MP2 and channel-truncated coupled cluster are `approximate` (§4).
- No method is `exact` in track 2 for now. Best values follow §6.

### 12.5 Site

Track 2 has its own section and tables. Its figures plot energy per electron against `rs` at
fixed N and cell, and against N at fixed `rs`, each result a dot.

## 13. Track 3: atoms, molecules and solids

Sections 2 to 11 apply to track 3 as to track 1. This section states what differs. The
conventions for hydrogen chains and sheets date from 2026-10-20 (the track opened on
2026-10-25); atoms, molecules and solids were added on 2026-11-11 (§1).

### 13.1 Instance

An instance is fixed by its nuclei and their positions, the charge, the spin sector, the boundary
(open, or a periodic cell), the Hamiltonian variant and the basis set. Four models share the track:

- `Hchain` and `Hsheet`: hydrogen chains and square hydrogen sheets.
- `Atom`: one nucleus.
- `Molecule`: two or more nuclei in free space (open boundary).
- `Solid`: nuclei in a periodic cell.

What is common to all four:

- Nuclei are fixed point charges (Born–Oppenheimer). A row with nuclear motion, or with finite
  nuclear size, is not a row of this track.
- Charge and spin: the id gives the charge (`q0` neutral, `q1` cation, `q-1` anion) and
  N_up − N_dn (`s<N_up − N_dn>`). The instance's energy is the lowest at that charge and N_up − N_dn.
  A source that names a multiplicity 2S + 1 and targets its lowest state gives a row on `s<2S>`;
  the reader checks that no state of higher spin lies below it, from the source's own statements.
  A row from another sector moves to that sector's instance (§2). The hydrogen chains and sheets keep
  their default (the neutral system, N_up − N_dn = 0 or 1) and carry no `q` or `s` in the id.
- Basis: each basis set is its own instance, named as the source names it (`STO-3G`, `6-31G`,
  `cc-pVDZ`, ...). An energy in a basis is a claim about the Hamiltonian projected onto that basis,
  and full CI in it is that instance's exact energy. Basis-free energies (continuum: real-space VMC
  and DMC, neural-network states such as FermiNet and PauliNet, explicitly correlated wave functions)
  go on a separate instance with `basis = none`. A complete-basis-set extrapolation is an
  `extrapolated` row on the `basis = none` instance (§13.4). In ids the basis is in lower case
  without punctuation (`sto3g`, `631g`, `ccpvdz`, `augccpvtz`, `none`).
- Hamiltonian variants: all-electron and non-relativistic unless the id says otherwise.
  - A pseudopotential (effective core potential) replaces the core electrons and changes the
    Hamiltonian, so its energies go on an instance whose id ends in the potential's name in lower
    case without punctuation (`_ccecp`, `_bfd`). Such an instance can be basis-free. The plain name
    means the potential the source uses on its heavier atoms, the others all-electron; which atoms
    carry it is stored in `params.variant`. A molecule with the potential on every atom, hydrogen
    excepted, is another Hamiltonian and takes `all` after the name (`_ccecpall`) (2026-11-12).
  - A frozen core (the core orbitals kept doubly occupied in their Hartree-Fock form) changes the
    Hamiltonian projected onto the basis, so frozen-core energies go on an instance with `_fc`: the
    standard chemical core (1s for Li to Ne, 1s2s2p for Na to Ar, and so on). A source that freezes
    another set states it, and the instance is `_fc<n>` with n frozen spatial orbitals.
  - Relativistic Hamiltonians are not in scope yet (§1).
- Geometry: positions are in bohr; the loader converts ångström from the printed value, never
  rounded first (1 Å = 1/0.52917721092 bohr), and stores the unrounded value.
- Two geometries are one instance only if they agree to 1e-4 bohr in every interatomic distance,
  with the same element at each nucleus. Rotations and translations do not matter. A source that
  prints a molecule's name with no coordinates, and cites no geometry file or set that gives them,
  creates no instance; its rows wait until the geometry is found (as for clusters, §2.1).
- Thermodynamic-limit (N → ∞) values are not rows, as twist averages are not in §12.

Each model:

- `Hchain` and `Hsheet`. Geometry: `chain` (N equally spaced protons on a line, spacing R) or `sheet`
  (N = L × L protons on a square grid of spacing R). A dimerised, relaxed or otherwise distorted
  geometry is a `Molecule` (open) or a `Solid` (periodic), not one of these. Boundary: `O` (open: a
  finite molecule) or `P` (periodic: N atoms in the repeated cell; a chain is periodic along its
  axis, a sheet in its plane). A periodic instance carries a twist as in §12.1: `Gamma` unless
  stated; a fixed twist with a stated vector is its own instance; a twist average is not a row.
  STO-6G is the main basis: for H10 in STO-6G, full CI, DMRG and AFQMC agree (Motta et al., PRX 7,
  031059 (2017)). Id: `Hchain/chain_<N>_<boundary>_R<R>_<basis>` and
  `Hsheet/square_<N>_<boundary>_R<R>_<basis>`, R in bohr without trailing zeros. Examples:
  `Hchain/chain_10_O_R1.8_sto6g`, `Hchain/chain_10_O_R1.8_none`, `Hsheet/square_16_P_R1.8_sto6g`. A
  twist other than Gamma adds `_tw<label>` as in §12.1. Any source's linear, equally spaced H_N goes
  on `Hchain`, and its open square H_4 on `Hsheet/square_4_O`, never on `Molecule`.
- `Atom`. Id: `Atom/<element>_q<charge>_s<N_up − N_dn>_<basis>[_<variant>]`, for example
  `Atom/Fe_q0_s4_none`, `Atom/C_q1_s1_none`, `Atom/Co_q0_s3_none_ccecp`.
- `Molecule`. Id: `Molecule/<formula>-<geometry>_q<charge>_s<N_up − N_dn>_<basis>[_fc][_<variant>]`.
  The formula is written in Hill order (C first, H second, then alphabetical; without C,
  alphabetical). The geometry label is:
  - for a diatomic, `R<R>` with R in bohr without trailing zeros: `Molecule/N2-R2.068_q0_s0_none`,
    `Molecule/BeO-R3.515_q0_s2_none`;
  - for a geometry taken from a published set or scan, the set's short name and the point:
    `g3` (the G3 set), `s22`, `bh76`, `bbmep07` (point 7 of a scan), `tors30` (a torsion angle of
    30°): `Molecule/CH4-g3_q0_s0_none`, `Molecule/C2H6-bbmep07_q0_s0_none`. The instance's
    `geometry_source` names the set and where its coordinates are;
  - otherwise `g<hash>`, the first six hexadecimal digits of a hash of the sorted interatomic
    distances with their elements, rounded to 1e-4 bohr: `Molecule/H2O-g7c1a2e_q0_s0_sto3g`. The hash
    (2026-11-12) is SHA-256 of the pairs written `<element>-<element>:<distance>` (the two elements in
    alphabetical order, the distance in bohr with four decimals), sorted and joined by `;`. The
    validator recomputes it from the stored positions.
  So one molecule label with several geometries gives several instances: the three full-CI values
  printed for "H2O in STO-3G" in three papers sit on three instances if their geometries differ.
  The instance stores every nucleus and its position (`params.geometry`, bohr).
- `Solid`. Id: `Solid/<formula>-<structure>-<supercell>_<N>_P_<parameter>_<basis>[_<variant>][_tw<label>]`,
  with N the number of atoms in the cell and the parameter `rs<rs>` (hydrogen) or `a<a>` (the
  lattice constant in bohr), for example `Solid/H-bcc-2x2x2_16_P_rs1.31_none` and
  `Solid/LiH-rocksalt-2x2x2_64_P_a7.6_none`. A cell that no named structure and single parameter
  fix (a dimerised hydrogen chain, a relaxed cell) is `Solid/<formula>-g<hash>_<N>_P_<basis>`, the
  hash taken as for `Molecule` over the cell vectors and every nucleus. The twist is as in §12.1.
  The instance stores the cell vectors and every nucleus. A source that puts N atoms of a cubic
  structure (sc, bcc, fcc, diamond) in a cubic box fixes the supercell: the box holds them only as
  k × k × k conventional cells. The spin sector is N_up = N_dn = N/2 unless the source states another,
  as for the chains and sheets (2026-11-29). The validator checks the cell volume, N (4π/3) rs³, and
  every nucleus's nearest neighbours against the structure.

### 13.2 Hamiltonian, units and storage

`H = -1/2 Σ_i ∇_i² - Σ_{i,A} Z_A/|r_i - R_A| + Σ_{i<j} 1/|r_i - r_j| + Σ_{A<B} Z_A Z_B/|R_A - R_B|`,
in Hartree atomic units, with fixed nuclei of charge Z_A at the positions R_A. On a basis instance,
H is projected onto the basis. On a pseudopotential instance, Z_A is the valence charge and each
nucleus adds its potential. The nuclear repulsion is a constant and stays in.

- Stored as the total energy in Hartree, nuclear repulsion included. Tables and the site show
  Hartree per atom for `Hchain`, `Hsheet` and `Solid`, and the total for `Atom` and `Molecule`.
- Periodic instances: the Coulomb sums run over all images, Ewald-summed, as for the electron gas
  (§12.2). The stored energy is that of one repeated cell. The treatment of the exchange divergence
  (a Madelung-type constant, or none) changes a periodic energy at finite N. The row states the
  source's treatment, and the loader converts from a stated convention. A source that states none is
  `needs_review` until it is found (§10).
- The loader converts, never a person by hand: per atom to total (× N); an electronic energy printed
  without the nuclear repulsion (the loader adds it, from the geometry); an energy per cell of
  another size; kcal/mol, eV and millihartree. A source that prints an energy per atom without N
  names no instance and gives no row.
- `dof` is the number of electrons. No `einf` is defined, so no V-score is computed; `Var(E)` is
  stored where printed (§9).

### 13.3 What is a row

A total energy at the instance's nuclei, geometry, charge, spin sector, boundary, twist,
Hamiltonian variant and basis. Not rows:

- thermodynamic-limit values from any extrapolation or embedding, finite-size-corrected energies
  and twist averages;
- energy differences: atomisation, ionisation, reaction and interaction energies, barrier heights,
  dissociation curves given relative to a reference point;
- energies at a geometry the source does not give;
- reference energies assembled from experiment (estimated non-relativistic energies built from
  measured ionisation energies with relativistic and other corrections removed): they are not the
  result of a calculation on the instance's Hamiltonian;
- values read from a figure (§8).

A correlation energy is a row only where the source prints the reference energy it is measured
from, on the same instance. The row then stores the sum and keeps the printed value as
`reported_as`.

### 13.4 `bound_type`

Section 4 applies unchanged. The recurring cases:

- Full CI in the instance's basis: `exact`. DMRG at a stated bond dimension, selected CI without its
  perturbative correction, CASSCF, MRCI, restricted and unrestricted Hartree-Fock, VMC and
  neural-network states: `variational`. DMRG extrapolated in the truncation error, and selected CI
  extrapolated in its perturbative correction: `extrapolated`.
- Basis-free: real-space VMC with any trial state (Slater-Jastrow, backflow, FermiNet, PauliNet,
  Psiformer and other neural networks) and explicitly correlated wave functions (Hylleraas,
  explicitly correlated Gaussians): `variational`. Fixed-node DMC and lattice-regularised DMC:
  `projected`. Nothing basis-free is `exact` except a closed-form energy (a one-electron species),
  which the validator evaluates (§14.4 is the pattern).
- Phaseless or constrained-path AFQMC, coupled cluster (CCSD and higher), MRCI with the Davidson
  correction (MRCI+Q), and embedding methods that converge with the fragment or active space (DMET,
  SEET): `projected`.
- Finite-order perturbation theory (MP2, NEVPT2, CASPT2, GF2), GW, RPA and density functionals:
  `approximate`. In track 3, CCSD(T) and other perturbative corrections to coupled cluster are
  `approximate` too, for now (2026-10-21); §4 is unchanged.
- A complete-basis-set extrapolation: `extrapolated`, on the `basis = none` instance. A method on the
  `approximate` list stays `approximate` there, as in §12.4.
- Not settled, `null` until read case by case (§4): free-projection AFQMC.

QMBL's full CI of the STO-3G hydrogen chains (`computed_by: "qmbl"`, DATA.md) is in the checks
record that is not ranked (§8.2); QMBL computes no new ones.

### 13.5 Site

Track 3 has its own section and tables. The figures plot, with each result a dot:

- hydrogen chains and sheets: energy per atom against R at fixed N, boundary and basis, and against N
  at fixed R;
- molecules: the energy against R for a diatomic, and against the scan point for a geometry scan; one
  column of dots per instance otherwise;
- atoms: one column of dots per atom and basis;
- solids: energy per atom against the cell size at fixed structure and parameter.

## 14. The thermodynamic limit

Track 1 also carries its Hamiltonians on the infinite lattice. Sections 2 to 11 apply to these
instances as to the finite ones; this section states what differs. They were added on 2026-10-25
(as a track 4 of their own until 2026-10-27).

### 14.1 Instance

An instance is a lattice Hamiltonian of track 1 (model, lattice and every coupling, §2) on the
infinite lattice. It has no site count, boundary or cluster.

- Couplings are as the source prints them. Two printed values are two instances, however
  close: at the critical transverse field a change of 1e-4 in h moves the energy per site by
  about 4e-5, more than an iPEPS energy's precision. Case: h = 3.04438 (Rader & Läuchli, PRX 8,
  031030) and h = 3.044 are two instances.
- A filling is the density per site as printed (`n`), not a particle number.
- Holstein and Hubbard-Holstein ids write the filling with its particle type, `f<n>` for spinless
  fermions and `e<n>` for electrons, then U, ω and g: `Holstein/chain_inf_f0.5_w1_g0.5`,
  `HubbardHolstein/chain_inf_e1_U2_w0.25_g0.1`. A "quarter filling" of electrons is n = 0.5.
- Spins are S = 1/2, as in track 1, unless the instance carries a spin length `S` (Heisenberg
  at S = 1 on the pyrochlore, checkerboard and crossed ruby lattices, Schäfer et al., PRL 131,
  096702). Its id ends in `_S<S>` (`Heisenberg/pyrochlore_inf_S1`).
- Shastry-Sutherland ids write each coupling with its letter, as the finite ids do (§2):
  `ShastrySutherland/square_inf_J0.8_Jd1`, J on the bonds of the square lattice and Jd on the dimer
  bonds. Honeycomb J1-J2 takes the J1-J2 form: `J1J2/honeycomb_inf_0.25` (2026-11-26).
- Id: `<Model>/<lattice>_inf[_<couplings>]`, the couplings in the order of track 1
  (`J1J2/square_inf_0.5`, `TFIsing/square_inf_3.04438`; Hubbard: filling, then U, then t').

### 14.2 Units and storage

Energies are per site. They are stored in track 1's stored convention for one site: 4 × the
S·S energy per site for Heisenberg and J1-J2, the Pauli energy per site for the transverse-field
Ising model, units of t for Hubbard and t-V. Tables and the site show the per-site energy in the
convention of track 1 (S·S for spin models). A source that writes the energy per bond or per
unit cell is converted by the loader, and the row says how. No V-score is computed: `einf` and
N are not defined. The instances are in `tdl/`, not in `data/`.

### 14.3 What is a row

An energy per site that the source states for the infinite system. Every row says how the limit
was reached (`how_tdl`):

- `closed form`: an exact solution (Bethe ansatz, free fermions);
- `infinite system`: a state of the infinite lattice at a fixed ansatz size (iPEPS, iPESS,
  iDMRG, VUMPS at a bond dimension D);
- `extrapolation in the ansatz`: in D, the truncation error, 1/ξ or the variance;
- `finite-size extrapolation`: of finite clusters, cylinders or tori to N → ∞ (QMC, DMRG, ED),
  with the sizes it used where the source states them;
- `series or approximate theory`: series expansions, spin-wave theory, coupled-cluster methods.

A finite-cluster energy is not a row here; it is a row of track 1. Of a series in D every value
the source prints is a row, as in track 1.

### 14.4 `bound_type`

- `closed form`: `exact`. The validator evaluates the closed form itself and stops the build if
  the row disagrees beyond its printed digits; an exact row whose closed form QMBL does not
  evaluate is not admitted.
- `infinite system` at a fixed D: `variational`. The energy per site of a state of the infinite
  lattice bounds the ground-state energy per site from above where the contraction (CTMRG,
  boundary MPS) is converged; the row states the environment dimension where the source does.
- `extrapolation in the ansatz` and `finite-size extrapolation`: `extrapolated`. A sign-free QMC
  energy extrapolated to N → ∞ is `extrapolated`, not `exact (stochastic)`: the extrapolation
  form is a choice.
- `series or approximate theory`: `approximate`. Embedding on the infinite lattice (DMET, bootstrap
  embedding) is here too, also when its energies are extrapolated in size (2026-11-25).
- Projector methods on the infinite lattice: `projected`, as in §4.

### 14.5 Site

The Table lists an infinite-lattice instance in its model's section after the largest cluster of
the same lattice, with its exact energy and the best value of each bound type (§6); the size
filter "infinite" selects them. Its API file is under `/api/tdl/`. The figures, which plot
against the site count, leave them out.

## 15. Track 4: the fractional quantum Hall effect

Sections 2 to 11 apply to track 4 as to track 1. This section states what differs. It dates from
2026-11-11. Published FQH energies are hard to compare because sources differ in three ways: the
background term, the shift (the flux at a given particle number) and Landau-level mixing. Each is
fixed here before any row is read.

### 15.1 Instance

An instance is fixed by the geometry, the number of electrons N_e, the number of flux quanta, the
Landau level, the interaction and the Landau-level mixing.

- Geometry: `sphere` (Haldane's sphere, flux 2Q through it, radius √Q ℓ_B) or a torus with its shape:
  `torus-r<L1/L2>` for a rectangle with side ratio L1/L2, `torus-hex` for the hexagonal torus, and a
  torus of another shape named by its modular parameter τ (`torus-tau<re>,<im>`).
- Flux and shift: on the sphere 2Q = ν⁻¹ N_e − 𝒮, where 𝒮 is the shift. The id gives 2Q, not ν and
  𝒮, so a state of one filling at two shifts sits on two instances. On the torus the id gives N_φ.
- Spin: without `_s` the electrons are fully spin-polarized. `_s<N_up − N_dn>` is the spinful
  system in that sector, as in track 3 (§13.1): its energy is the lowest at that N_up − N_dn, for
  example `FQH/sphere_6_O_2Q9_coul_LL0_s0` (ν = 2/3). The Zeeman energy is left out; at fixed
  N_up − N_dn it is a constant, and the loader removes it where the source includes it. Multi-layer
  systems are not in scope yet.
- Landau level: `LL<n>`, the index of the partially filled level (0 is the lowest); the levels below
  it are filled and inert.
- Interaction:
  - `coul`: the Coulomb interaction e²/(εr), with the chord distance on the sphere. A source that
    writes the Coulomb interaction through its Haldane pseudopotentials gives a row of `coul`.
  - Model Hamiltonians: `V1` (only the V1 pseudopotential), `V1V3`, `3body` (the three-body
    projector whose zero-energy state is the Moore-Read state), named after their terms. Each is its
    own instance; the pseudopotential values are in `params`.
  - Finite thickness: the Coulomb interaction softened by the extent of the electron layer, named by
    its model and width w in units of ℓ_B: `_zds<w>` for the Zhang–Das Sarma form e²/(ε√(r² + w²))
    and `_sqw<w>` for an infinite square well of width w with the electrons in its lowest subband.
    Another profile gets a short name when a source needs one, with its definition in `params`.
    Each model and width is its own instance, for example `FQH/sphere_10_O_2Q27_coul_LL0_zds1`.
  - A screened interaction is not in scope yet.
- Landau-level mixing: κ = (e²/εℓ_B)/(ħω_c). Without `_k`, κ = 0: the Hamiltonian is the interaction
  projected onto the level, and only the interaction energy counts. `_k<κ>` is the Hamiltonian with
  every level and the kinetic energy at that κ. It is defined on `LL0` only: mixing in a higher
  level is not in scope yet, since sources differ on whether the filled levels below mix.
- The instance's energy is the lowest state at its N_e and flux, over all angular momenta (sphere)
  or all momenta (torus). A lowest energy within one sector is a row only where that sector holds the
  ground state (§6); other sector minima go to the instance's `spectrum`.
- Id: `FQH/sphere_<N_e>_O_2Q<2Q>_<interaction>_LL<n>[_s<N_up − N_dn>][_<thickness><w>][_k<κ>]` and
  `FQH/torus-<shape>_<N_e>_P_Nphi<N_φ>_<interaction>_LL<n>[_s…][_<thickness><w>][_k<κ>]`, for example
  `FQH/sphere_12_O_2Q33_coul_LL0` (ν = 1/3, 𝒮 = 3) and `FQH/torus-hex_10_P_Nphi30_coul_LL0`.

### 15.2 Units and storage

- Units: e²/(εℓ_B), with the unrescaled magnetic length. Sources that rescale ℓ_B to
  ℓ' = √(2Qν/N_e) ℓ_B (used to speed the extrapolation to N_e → ∞) print energies times
  √(2Qν/N_e); the loader divides the factor out where the source states it.
- Background: the stored energy includes the neutralizing background. On the sphere that is the
  electron-background and background-background energy, −N_e²/(2√Q) in total; on the torus the
  Coulomb sum is Ewald-summed with the Madelung term, as in §12.2. A source that leaves the
  background out (most pseudopotential calculations do) is converted by the loader; one that does
  not say whether it is in is `needs_review` (§10).
- With finite thickness, the background is computed with the same softened interaction as the
  electrons. A source that uses another background states it, and the loader converts.
- Model Hamiltonians have no background: their energies are stored as computed, in the units of the
  pseudopotential coefficients.
- With Landau-level mixing (`_k`), the stored energy is the total minus the kinetic energy of the
  filled lowest level, N_e ħω_c/2 = N_e/(2κ) in units of e²/(εℓ_B), so the κ → 0 limit is the
  projected instance's energy.
- Stored as the total energy; tables and the site show the energy per electron. `dof` is N_e. No
  `einf` is defined, so no V-score is computed.

### 15.3 What is a row

A finite-N_e energy on the instance. Not rows: extrapolations to N_e → ∞, gaps (neutral or charged),
energies per particle relative to another state, overlaps, and energies read from a figure (§8).

### 15.4 `bound_type`

Section 4 applies unchanged. The recurring cases:

- Without mixing (κ = 0) the Hilbert space of the level is finite. Exact diagonalization in it is
  `exact`.
- DMRG at a stated bond dimension, composite-fermion wave functions (projected into the level by any
  scheme, the projection being part of the state) and neural-network states: `variational`.
- With mixing (`_k`): exact diagonalization or DMRG in a truncated set of levels is `variational`
  (the levels kept go in `method_detail`); fixed-phase DMC is `projected`. An energy of an effective
  Hamiltonian that treats mixing perturbatively (two- and three-body corrections to the
  pseudopotentials) is `approximate`, since it is not the energy of a state of the instance's
  Hamiltonian.
- An extrapolation in the number of levels or in the bond dimension is `extrapolated`.

### 15.5 Site

Track 4 has its own section and tables. Its figures plot the energy per electron against 1/N_e at
fixed filling, geometry, interaction and κ, each result a dot; instances at different N_e are
different Hamiltonians, so no line joins them.

## 16. Track 5: two-dimensional quantum dots

Sections 2 to 11 apply to track 5 as to track 1. This section states what differs. It dates from
2026-11-11.

### 16.1 Instance

An instance is fixed by the electron numbers N_up and N_dn and the trap frequency ω.

- The electrons move in a plane, in the harmonic trap ½ ω² r², with the Coulomb interaction 1/r of
  a strictly two-dimensional system. No magnetic field. A finite thickness, a softened interaction,
  an anisotropic or non-harmonic trap, or a magnetic field is another Hamiltonian and not in scope
  yet (§1).
- The instance's energy is the lowest at its N_up and N_dn, over all angular momenta L. A source that
  fixes L gives a row only where that L holds the ground state (§6).
- Id: `QDot2D/harmonic_<N>_O_<N_up>_<N_dn>_w<ω>`, ω in effective Hartree to 6 significant digits
  without trailing zeros, for example `QDot2D/harmonic_6_O_3_3_w0.28`; an ω without a finite decimal
  (1/6, 1/λ² at λ = 3) is rounded in the id and stored exactly in `params.omega`:
  `QDot2D/harmonic_2_O_1_1_w0.166667` (2026-11-29). A spin-polarized dot has N_up = N, N_dn = 0.

### 16.2 Hamiltonian, units and storage

`H = Σ_i (−½ ∇_i² + ½ ω² r_i²) + Σ_{i<j} 1/|r_i − r_j|`, in effective atomic units (ħ = m* = e²/ε = 1;
the effective Hartree is m*/ε² Hartree).

- Stored as the total energy in effective Hartree.
- The loader converts, never a person by hand: energies in units of ħω (× ω); sources that set the
  interaction strength λ = 1/√ω with ħω = 1 (× ω, at ω = 1/λ²); sources in meV for a stated material
  (from the m* and ε they state; a source that states none gives no row until they are found); a
  trap written ω² r² without the ½, or ω r².
- `dof` is N. No `einf` is defined, so no V-score is computed; `Var(E)` is stored where printed (§9).

### 16.3 What is a row

A total energy on the instance. Not rows: addition energies and chemical potentials (differences
between particle numbers), excitation energies, extrapolations in N, and values read from a figure
(§8).

### 16.4 `bound_type`

Section 4 applies unchanged. The recurring cases:

- Two electrons: the centre of mass separates (its energy is ω) and the relative motion is a
  one-dimensional radial equation. Closed-form energies at special
  ω are `exact` and checked by the validator.
- Configuration interaction (exact diagonalization) in a finite one-particle basis (Fock-Darwin or
  harmonic-oscillator orbitals): `variational`, since the basis spans a subspace; the basis size goes
  in `method_detail`. An extrapolation in the basis size is `extrapolated`.
- VMC and neural-network states: `variational`. Fixed-node DMC: `projected`. Coupled cluster:
  `projected`, as in §12.4. Hartree-Fock: `variational`. MP2 and density functionals: `approximate`.

### 16.5 Site

Track 5 has its own section and tables. Its figures plot the energy against ω at fixed N_up and
N_dn, and against N at fixed ω, each result a dot.
