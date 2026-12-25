# Full-phonon exact macroscopic checkerboard charge–lattice distortion tracking, finite O(1/V) corrections

Research-only mathematical synthesis of actual Holstein thermal charge caps and full-oscillator EOM. Known prior exact phonon/charge propagator relation attributed to Manuel Weber, Fakher F. Assaad, Martin Hohenadler, “Phonon spectral function of the one-dimensional Holstein-Hubbard model”, arXiv:1504.07446v2 https://arxiv.org/pdf/1504.07446, Eq(7), Sec V.A, Appendix Eq(A.2). Their convention uses mass-normalized physical Q, coupling −g Q ρ; our convention +g n_i X_i with X_i=b_i+b_i† dimensionless, so bare propagator 2ω/(ν²+ω²), factors below differ accordingly. The propagator identity and harmonic static equilibrium relation are not new; here independently derive finite-size quantitative equal-time tracking from exact full-space identity and f-sum with explicit application to independently certified macroscopic charge caps. No literature priority claim, no CDW/order existence/absence, superconductivity or T_c claim.
Source actual models Holstein/square_inf_e0.5_w1_g1, Holstein/square_inf_e1_w1_g0.7, t=ω=1, fixed n=.5/1, g=1/.7, U=0, even square periodic compatible density canonical tori. Official source blobs d2d9137ecdf9e813839c8e07e1b8183c47cb1217 and 923e294327d820f3c95c7bc5436d0ca5ef5432bf, source pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16 (prior verified). Thermal charge caps registered and independently audited in research-index CERTIFIED_PHYSICAL_STATE_RESULTS.md entry “Actual square Holstein canonical thermal checkerboard-density amplitude caps”, folder research/certified-holstein-thermal-staggered-density (prior author/independent proof). Prior full-phonon KMS/weak commutator audits: chain receipt75695e3a82f1b6a0bbf4152018b009b326e1c9e0, square transfer registry commit c34ecb914649b80a7a584686761cc03cf074bb0a and thermal free-energy commit1a207df71d2926f684e7b46537fbd070e0c77c40. Checker Git f5773c0fd0e479b91e239d1191ab3d96dddb725c, exact 12-row JSON 960e0696b01f11cdad789518d18817c150c5b0ec, execution <1s. Independent review requested. No public edits.

## 1. General finite-volume exact identities, Hermitian test mode
Let H=−K+onsite electron terms+Σ_i [ω b_i† b_i+g n_i X_i], K real nearest-neighbor hopping positive sign, t>0, ω>0, fixed finite V lattice, canonical electron charges, β=1/T>0. Full oscillator Fock spaces unbounded, no cutoff. For real fixed test weights f_i (e.g. staggered η_i=(-1)^(x+y), even periodic torus), set M=Σ f_i n_i, X=Σ f_i X_i, V_f=Σ f_i². At staggered Q=(π,π) sum η=0, so raw M and mean-centered n_i−n coincide; uniform shift of X cancels also. For generic nonzero momentum test f with sum0 same. If uniform or nonzero mean f, identities hold raw M,X or jointly shifted operators M−m0, X+2g m0/ω as appropriate. No assumption state translation invariant needed for commutators, only original density-coupled Hamiltonian and finite Gibbs. Possible added staggered electronic density field commutes all densities/oscillator operators and doesn't alter identities; external oscillator force would change source and is excluded.

Thermal time correlations G_AB(τ)=Z^-1 Tr[e^{-(β−τ)H} A e^{−τH} B], τ∈[0,β], evaluated with periodic time ordering. Bosonic ν_n=2πn/β, Fourier coefficient G_AB,n=∫_0^β e^{iντ}G_AB(τ)dτ, inverse equal-time G_AB(0)=T Σ_n G_AB,n when continuous and absolutely summable. EOM:
[H,X]=ω Σ f_i(b_i†−b_i), [H,[H,X]]=ω²X+2ω g M.
[M,X]=[M,[H,X]]=0, [[H,X],X]=−2ω V_f I (CCR). Thus G_XM periodic value and derivative endpoints coincide by KMS, interior G_XM''=ω²G_XM+2ωg G_MM. G_XX value periodic, derivative jump at seam G'_XX(0)-G'_XX(β)=〈[[H,X],X]〉=−2ω V_f. Hence distribution equation (−∂τ²+ω²)G_XX=2ω V_f δ_periodic−2ωg G_MX, G_XM counterpart without contact. Necessity of contact: g=0 must recover full free oscillator variance incl vacuum + thermal coth. 
Bare D0(τ)=[e^(−ωτ)+e^(−ω(β−τ))]/[1−e^(−βω)], positive symmetric and derivative jump −2ω; solves (−∂²+ω²)D0=2ωδ. D_n=2ω/(ν_n²+ω²). Use G_MM(τ)=G_MM(β−τ) by Hermitian spectral interchange; KMS G_MX(τ)=G_XM(β−τ). Thus Fourier coefficients exact:
 G_XM,n=G_MX,n=−g D_n G_n,
 G_XX,n=V_f D_n+g² D_n² G_n,
 G_n=G_MM,n.
These are the standard phonon/charge response relations adapted to unshifted conventions. Means also satisfy at finite Gibbs 〈X〉=−2g/ω〈M〉 from thermal double commutator expectation0; in symmetry-preserving torus staggered means zero, so nontrivial physical statement concerns squared amplitudes.

Full-space rigor: LF transforms H to ωP plus bounded electron/dressed hopping terms at finite V; original H selfadjoint on D(P), linear density-phonon terms relatively P-bounded with arbitrary small relative bound, finite oscillator core. Compact resolvent, trace-class Gibbs and finite 〈P〉 by compare ωP±bounded after LF. Original oscillator X and first double commutator linear oscillators + bounded charge have finite thermal second moments (bounded LF displacement). Weak-form commutators calculated on core extend to D(H) through graph norm; eigenvectors in D(H) satisfy matrix-element relation (E_a−E_b)^k X_ab for k=1,2 without assuming X maps into D(H). Absolute uniform convergence differentiated X/M and X/X trace series on τ∈[0,β] via weighted arithmetic-geometric mean of endpoint Boltzmann factors and Cauchy–Schwarz. For X/X second derivative, |(Ea−Eb)^2 X_ab X_ba| controlled by matrix elements of double commutator and X, each thermal square summable; similarly first derivative, endpoints. These justify equations and jumps in full oscillator Gibbs. Density M bounded finite V; fsum finite. Fourier coefficients absolutely summable by following bounds and D_n=O(n^-2); equal-time inversion legitimate. No finite Hilbert truncation or static approximation.

## 2. Exact density f-sum and thermodynamic scale
Choose Hermitian real M. Thermal spectral G_n≥0 for every n, including zero (degenerate E_a=E_b contributions at n=0 are β e^-βEa). For n≠0,
 G_n = Σ_ab |M_ab|² (r_a−r_b)(E_b−E_a)/[(E_b−E_a)²+ν_n²],
 r_a=e^-βEa/Z. Nonnegative termwise. Hence
 ν_n² G_n ≤ Σ |M_ab|²(r_a−r_b)(E_b−E_a) = 〈[M,[H,M]]〉 = S_f ≥0.
By CAR onsite terms/density-phonon coupling commute M, double comm only hopping:
 [M,[H,M]]=Σ_〈ij〉 (f_i−f_j)^2 K_ij
 with K_ij=tΣσ(c_iσ† c_jσ+h.c.). For staggered nearest-neighbor bipartite f=η, difference²=4 exactly even seams, so S_Q=4〈K〉≥0. No static phase assumption; O(V) since K bounded extensive. 
For even periodic square L≥4, V=L², each one-spin one-body adjacency h has trace0 and Tr h²=4Vt². One-spin occupation ρ_σ (reduced Gibbs) 0<=ρ<=I, Trρ=pV, p=n/2 (balanced), including after tracing all phonons. Cauchy centered ρ gives Tr hρ≤sqrt[Tr h² Tr(ρ−pI)²]≤2Vt√[p(1−p)], because Trρ²≤Trρ. Two spins yields exact finite κ=4t√[(n/2)(1−n/2)] with 〈K〉/V≤κ, independent V. For actual finite periodic L=32 illustration, exact sharper upper from two spin sums of top pV eigenvalues 2t(cos kx+cos ky), directed cosine intervals and sorted upper values. At actual densities this yields ≤1.312472033 and1.618544827 respectively; general compatible κ≤1.732050808 and2. No use of infinite cutoff as a finite upper. Thermodynamic Pauli caps converge to corresponding band integrals (quarter ≤1.31331822, half ≤1.62113894 previously audited); these may be used for TDL statements but not asserted finite. For fixed T,ω,g and square size →∞ corrections below scale 1/V with finite κ uniform. For arbitrary real bounded mode f, S_f≤Σ |f_i−f_j|²||K_ij||=O(V) (||K_ij||≤2t), so same general conclusion with S_f replacing 4κV; no assumption each bond correlator positive in broken-symmetry state.

## 3. Exact Matsubara sums and finite equal-time bounds
For Q define A=〈M²〉/V², C=〈XM〉/V² (equal-time Hermitian commuting X,M real), B=〈X²〉/V². Let a=2g/ω, g>=0 without loss of generality (oscillator sign flip), x=βω/2>0, c=coth x, s=csch² x.
Over n, D_n≤D_0=2/ω; G_n positive. Thus
 C=−g T Σ D_n G_n/V² ≤0;
 ε=C+a A=(gT/V²) Σ_(n≠0)(2/ω−D_n)G_n ≥0;
 B=c/V+a² A−δ, δ=(g² T/V²) Σ_(n≠0)((2/ω)^2−D_n²)G_n≥0;
 residual R=X+aM: 〈R²〉/V²=c/V+(g² T/V²) Σ_(n≠0)(2/ω−D_n)^2G_n≥c/V.
The zero-frequency density contribution cancels exactly in ε,δ,R; no static replacement of finite system.
Using integral of explicit D0 and inverse Fourier at τ=0,
 S1=T Σ_n 1/(ν_n²+ω²)=c/(2ω).
 Differentiate termwise at fixed β,ω>0 (uniform absolutely convergent derivative in positive neighborhood):
 S2=T Σ_n 1/(ν_n²+ω²)^2=−(1/(2ω))∂_ω S1=c/(4ω³)+β s/(8ω²).
Mixed: factor (2/ω−D_n)=(2/ω)ν²/(ν²+ω²); use G_n≤4κV/ν²:
 0≤ε≤(8gκ/(ω V)) [S1−T/ω²] =4gκ(c−1/x)/(ω² V).
Phonon: (2/ω)^2−D_n²=(4/ω²)ν²(ν²+2ω²)/(ν²+ω²)^2:
 0≤δ≤(16g²κ/(ω² V))[S1+ω² S2−2T/ω²] =4g²κ(3c+x s−4/x)/(ω³ V).
Residual: (2/ω−D_n)^2=(4/ω²)ν^4/(ν²+ω²)^2:
 c/V≤〈R²〉/V²≤c/V+(16g²κ/(ω² V))[S1−ω² S2] = [c+(4g²κ/ω³)(c−x s)]/V.
Here S1−ω²S2 already zero n=0 term, no subtraction needed. Bracket factors nonnegative from positive sums even near high T where cancellation. 
Static staggered susceptibility zero mode: A_stat=T G_0/V² (χ_Q=G_0/V), exact
 0≤A−A_stat = TΣ_(n≠0)G_n/V² ≤(4κT/V)Σ_(n≠0)1/ν_n² = βκ/(3V) using Σ_{n≠0}1/n²=π²/3. Thus any macroscopic quadratic order lies in static Matsubara mode in limit, not assumed. No bound here on actual susceptibility χ_Q uniform (could scale V if order).
For arbitrary real bounded f, replace c/V by c V_f/V², 4κ/V by S_f/V² in all bounds, and static gap S_f β/(12V²); same proof. For complex momentum q writing f=cos qr and sin qr, take sum of real Hermitian modes, so 〈M_q† M_q〉=〈M_cos²+M_sin²〉, likewise X and residual. Their combined V_f=V and S_f O(V) since sum (diff cos)^2+(diff sin)^2=|e^{iqi}−e^{iqj}|²≤4. Mixed REAL part tracking same, full complex mixed converges by Cauchy on combined residual (O(V^-1/2) suffices); inversion symmetry of ordinary periodic symmetric Gibbs makes imaginary piece zero. We do not claim arbitrary complex-mode n spectral function is even without these conditions. Exact numeric benchmark only self-conjugate Hermitian checkerboard Q, even tori.

## 4. Consequence, phase and finite-size scopes
At fixed β>0,ω>0,g with κ uniform, V→∞ on any compatible Gibbs sequence:
 |C+a A|→0, |B−a² A|→0, 〈(X+aM)^2〉/V²→0 (mean-square tracking). If limiting charge squared amplitude nonzero, phonon one nonzero exactly factor a² and mixed anticorrelated exactly factor −a; converse at g≠0. If A→0 then B,C→0. Any subsequential limit has same relations, no assumption existence of unique state or spontaneous order. Means in electronically staggered-field selected Gibbs similarly exact derivative relation at finite volume with field commuting densities and oscillator operators. g=0 limit decoupled B=c/V, C=0, R=X, correction terms zero, cannot infer charge order from phonon if g=0 (state explicitly). q=0 fixed-number density M=N constant, S_f=0, variance spectral only n=0, uniform shifted oscillator gives exact free residual; also empty/full staggered M=0 gives free oscillator, no spurious order. If β or ω scaled with V, current statements fixed T, positive ω; finite formulas remain exact but limits require checking coefficients. No actual CDW existence/absence or phase claim from nonzero upper cap. 
Using prior independently certified A caps for actual 2D models, TDL phonon squared amplitude limsup B≤a² A_cap and mixed |C|≤a A_cap:
T=.25,.5,1,2,4,8, quarter n=.5,g=1:
A caps .234148629/.246264919/.249999711/.213035294/.050722755/.012236440
B caps .936594516/.985059676/.999998844/.852141176/.202891020/.048945760
|C| caps .468297258/.492529838/.499999422/.426070588/.101445510/.024472880.
Half n=1,g=.7:
A caps .939162523/.976064563/.999948457/.528071358/.130623844/.032081810
B caps 1.84075854508/1.91308654348/1.95989897572/1.03501986168/.25602273424/.06288034760
|C| caps 1.3148275322/1.3664903882/1.3999278398/.7392999012/.1828733816/.0449145340.
All derived exact rational products; no phonon-amplitude measurements, no assumption charge A saturates upper. Low T inherited weak caps; T1 tiny parent charge improvement remains tiny. 
Illustrative finite periodic 32×32=1024 sites same n/g/T, exact finite κ as above, finite corrections separately (not using TDL A cap as finite A bound). At T8 quarter ε≤.000106782, phonon subtraction δ≤.000213619, free addition c/V≈.01564534 with outward cap in JSON, residual² ≤.015858848; half ε≤.000092179, δ≤.000129084, c/V≤.01564534, residual² ≤.015774356. At T=.25 quarter ε≤.002754729, δ≤.006480269, residual² ≤.005551650; half ε≤.002377999, δ≤.003915830, residual² ≤.003755569. Full 12 rows exact coefficients (uniform compatible finite and illustrative L32, static zero-mode gap included), TDL inherited caps separately in data. Directed sqrt, log/exp/cos reused independently audited author arithmetic; exact finite Pauli sums and rounding, g=0 and κ=0 negative controls all6 T pass. New finite errors and macroscopic relation proven, known propagator relation credited; no claim first in literature or external submission.
