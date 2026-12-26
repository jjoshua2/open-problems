# Finite canonical spinless t–V: static and imaginary-frequency density susceptibility

Author: agent-assisted research, 2026-12-26. A new **response inequality application**, not a claim of first discovery of moment/spectral inequalities. Independent review requested. No energy bound update, no real-frequency lineshape determination, no conductivity/stiffness, no thermodynamic limit, no CDW phase/Tc or monotonicity conclusion.

## Actual finite target and dependencies

(H=K+VD, K=-\sum_{\{i,j\}}(c_i^\dagger c_j+c_j^\dagger c_i),\ D=\sum_{\{i,j\}}n_i n_j) in units t=1, exactly one unordered nearest bond; 32-cycle P rank16 or 8×8 P rank32, V=1,2,4. Gibbs trace over **full fixed-rank canonical sector**, no momentum-sector restriction. Only T>0. The six actual pin and live reads (identical SHA pairs), N, lattice, boundary, rank and coupling are in official_metadata.json; upstream QMBL ref 8f93cdc52874c5da118c520485f6ce9b5d2eda16, source path data/<instance_id>.json. Source metadata only, no numerical leaderboard energy used.

Dependencies are independently audited existing exact files in jjoshua2/open-problems, research-index:

* research/certified-spinless-tv-finite-named-thermal-contrasts: interval_rows.json Git 02d06ef663dea4d2800210d7087ba9b06c1dd465 (72 named rows; prior_intervals.json here byte-identical), verify.py Git 5d1befef707c9f11642ea0e2eacbfc91131f656c and INDEPENDENT_AUDIT.md b6310bd142296ddaf7698a4d3ac9ba7cb0bba1b1. In particular free K/site lower −317286574613/500000000000 (chain) or −791053391/10^9 (square), V4 square energy floor −849311/4800000, V4 square trial U=−4003314469/25000000000.
* research/certified-tv-finite-momentum-pressure-tilts: rows.json Git 67e059eeca296b0f7e37d46567e06d174b897ef2 (prior_pressure.json here byte-identical), independent audit Git 0d68be1dd8a61c453ef262b4665e99dcb1b36c6e (registered efd0975b8a50443c9022c717480d8de0237a265c). Uses sign normalized M=(1/N)∑ f_i(2n_i−1), thus this paper's S=(N/4)⟨M²⟩. Low table square V4 only includes audited occupied unordered bonds C_U and nonstripe/stripe structure caps, 36 positive T. High table signed pressure M² endpoints for both modes as applicable.
* All these source records and bounds are used only at identical geometry, interaction, rank and exact named T; no interpolation or uncontrolled estimate. Free kinetic operator bound applies all states. If a named T is missing from kinetic table use universal 0≤κ≤−L_free (finite Gibbs hopping sign even by bipartite gauge and free-energy concavity). For low square V4 additionally κ=4C−e≤4C_U−L, κ≥−U−T log2 (D≥0, Gibbs variational F≤U, entropy ≤N log2). Here log2<7/10 by the first four terms of exp(7/10)>2. Intersect only exact valid bounds. All 205 mode rows are union of these temperature sets, not 205 distinct Hamiltonians.

## Response conventions and spectral proof

For nonzero checker q=(π) or (π,π), or square stripe q=(π,0) and its symmetry twin, the site sign f_i=±1, ∑f_i=0. Normalize O=Σ f_i(n_i−1/2)/√N, Hermitian. Translation invariance of positive-T Gibbs gives ⟨O⟩=0, so connected=uncentered. Zero mode O_0=(N_f−N/2)/√N=0 identically: all its response exactly zero (do not treat as compressibility). Let S=⟨O²⟩, χ=∫_0^β ⟨O(τ)O(0)⟩ dτ, G_j=∫_0^β exp(iν_jτ)⟨O(τ)O(0)⟩dτ, ν_j=2πjT. χ is the static isothermal susceptibility to −h O (d⟨O⟩/dh at 0), equivalently per-site susceptibility to −h√N O with response of O/√N. S is dimensionless, χ and G have inverse-energy units, moments F and M3 energy and energy³. **χ is not S**.

In finite number sector all operators bounded, finite matrices, no domains/limit exchanges. For each unordered energy-eigenstate pair with energy difference ω=E_b−E_a>0, assign positive measure dμ=2(p_a−p_b)|O_ab|²/ω at ω. Include zero-frequency mass β Σ_{E_a=E_b} p_a|O_ab|² (ordered sum, including diagonal and distinct degenerate states). Then
χ=∫dμ,
F=⟨[O,[H,O]]⟩=∫ω²dμ,
J=i[H,O], M3=⟨[J,[H,J]]⟩=∫ω⁴dμ,
S=∫g(ω)dμ, g(ω)=(ω/2)coth(βω/2), g(0)=T,
G_j=∫ω²/(ω²+ν_j²)dμ for j≠0, zero-frequency mass contributes only to G_0=χ.
These follow from paired finite spectral sums, no nondegeneracy assumption. KMS Fourier sum βS=χ+2∑_{j≥1}G_j is exact, absolute via G_j≤F/ν_j² (finite F) and includes zero-energy contact term.

Since sinh x≥x, coth² x≤1+x^{-2}; g²≤ω²/4+T². Cauchy yields
 S²≤χ(F/4+T²χ), and g≥T gives χ≤S/T.
Thus lower χ from exact positive root of T²χ²+F_Uχ/4≥S_L²; checker uses rational bisection, no float. Upper χ from β S_U−2 Σ_{j=1..8} G_j,L. For any mode q (complex), O_q=∑ exp(iqr_i)(n_i−1/2)/√N; static response defined with adjoint, can split Hermitian real/imaginary, inversion symmetry annihilates cross terms, χ_q≤S_q/T with S_q=⟨O_q†O_q⟩. Prior D4 mode caps therefore valid static upper for *all* other modes (not claiming positive lower for them). Stripe twin exact by C4 symmetry.

Let dη=ω²dμ, mass F, second moment M3. If F>0, Jensen x↦1/(x+ν²) gives G_j≥F²/(M3+Fν_j²) for j≠0, and χ≥F²/M3 by Cauchy (or Jensen restricted ω>0). Monotonic in F≥0 for fixed M_U, so replace F by F_L. Also S≥(1/2)∫ω^{-1}dη≥F^{3/2}/(2√M3). And dη([0,W])≥F−M3/W², so W²=2M_U/F_L yields ≥F_L/2 of **positive-frequency f-sum weight** below or at W (not probability, not minimum excitation gap). No lineshape inference. If F_L=0, this moment lower is unresolved, not zero response. The named G upper F_U/ν_j² follows pointwise; π brackets 3<π<22/7. For static G_0 only reported χ interval, including contact mass. All rational grid endpoints rounded outward to 10^-12; exact cutoff squared and weight preserved.

## Third moment: bounded density interaction, not an oscillator proxy

Let one-body h=-A, A nearest adjacency, f diagonal. Active adjacency A' consists of bonds flipping f, z' active degree (checker z'=z=2d; stripe z'=2). Δ=f h f−h=2A'. Both h,Δ are translation convolutions and commute; fΔf=−Δ. One-body j=i[h,f]/√N=−iΔf/√N. On full Fock, O=dΓ(f)/√N, J=dΓ(j), and dΓ Lie homomorphism exact in fixed rank. Direct identities:
 [f,[h,f]]=2Δ,
 [j,[h,j]]=2Δ³/N.
F=−4⟨K_active⟩/N=4 z'/z κ by symmetry (κ=−⟨K⟩/N; ring checker factor 4, square checker factor 4, square stripe factor 2). For a Hermitian trace-zero one-body m, ||dΓ(m)||≤Tr|m|/2 (sum of positive eigenvalues), valid unrestricted or restricted rank; same for anti-Hermitian after multiplication by i. Trace Δ³=0 by sign flip. If w4=(A'^4)_ii, normalized sums Tr Δ²/N=4z', Tr Δ⁴/N=16w4. Thus kinetic M3 contribution ≤Tr|Δ³|/N≤8√(z'w4). Actual ring32 / stripes w4=6, square checker w4=36; exact adjacency replay confirms. Use 7/2≥√12 and 5/2≥√6 or exact 12,6.

Center D_i=n_i−1/2, ||D_i||=1/2. D=Σ D_i D_j + (z/2)N_f −Nz/8; the rank-linear and constant pieces commute with J (equivalently fixed rank constants). For E_i=|i⟩⟨i|, A_i=[J,D_i]=dΓ([j,E_i]), M_i=[J,[D_i,J]]=dΓ(2jE_i j−j²E_i−E_i j²). Both one-body matrices trace zero. j_ii=0 and ||j e_i||=2√z'/√N, ||j² e_i||=4√w4/N. First anti-Hermitian matrix rank≤2 with singular values ||j e_i||; second trace-norm ≤2||j e_i||²+2||j² e_i|| (rank-one triangle). Hence ||A_i||≤2√z'/√N, ||M_i||≤4(z'+√w4)/N. Derivation does not assume operator positivity.
 [J,[D_iD_j,J]]=M_i D_j+D_i M_j−2 A_i A_j.
Each operator product bounded by product of norms (noncommutation allowed), bond absolute norm ≤4(3z'+√w4)/N. There are Nz/2 distinct unordered interaction bonds; V≥0. Therefore
 M3 ≤ M_U = 8√(z'w4)+2zV(3z'+√w4)
with roots rounded up as above; no repeated charge terms and no fermion sign assumptions. This bound is deliberately conservative. algebra.py verifies exact integer one-body geometry, f-sum and current double commutator, plus the entire centered-bond product identity with independent literal ordered CAR on actual ring rank3 diagnostic, 6-ring rank3 and 6×6 rank2 for each mode. These controls aren't actual canonical thermal states or independent peer review. Finite dimension ensures moments and Gibbs differentiability exist. No full-oscillator issue here.

## Reproduction / negative controls

python -B verify.py yields response_rows.json (exact Fraction arithmetic). OPENBLAS_NUM_THREADS=1 python -B algebra.py additionally verifies integer CAR sparse matrices via NumPy/SciPy. Geometry rank of these controls explicitly distinct from canonical thermal source. The prior exact input tables included byte-identically, original input SHA verified. All 205 evaluated mode rows, 106 strictly positive first moment and imaginary-frequency lower at every finite nonzero Matsubara frequency (99 first-moment nonwins); 155 positive χ, including 49 with only equal-time positive floor, 50 unresolved χ. All 36 low V4 named comparisons saved; exactly five checker-vs-both-stripe strict χ preferences T=.025,.05,.09,.10,.11, zero all-mode preference, remaining named T≥.12 nonwins (not absence of preference). At T=.10, χ_Q≥20.17790956663 vs either stripe≤13.25815641655; at T=.05 χ_Q≥46.905154596548 vs stripe≤24.866239834384. These are finite positive-T **static linear response** rather than equal-time order. No claim of ordering of χ at intermediate temperatures, across couplings, or thermodynamic scaling. S3 bounds, frequency response and spectral cutoff statements are compatible with previous equal-time caps; the weak dynamic lower alone does not establish static checker-vs-stripe preference. No actual ground handling; no phase transition or true spectral gap.
