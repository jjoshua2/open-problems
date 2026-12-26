# Quantitative distant-shell electron addition: actual molecular vertical ionization lower

All-electron nonrelativistic Coulomb fixed nuclei, atomic units. G. M. Zhislin's classical qualitative theorem binds N<Z+1: [A study of the spectrum of the Schrödinger operator for a system of several particles, Tr. Mosk. Mat. Obs. 9 (1960), 81–120](https://www.mathnet.ru/php/archive.phtml?jrnid=mmo&option_lang=eng&paperid=97&wshow=paper), [1961 correction](https://www.mathnet.ru/php/archive.phtml?jrnid=mmo&option_lang=eng&paperid=127&wshow=paper). We credit known positivity and do not claim novelty or literature-best quantitative constant; this standalone explicit constructive calculation gives actual tiny lower endpoints without requiring ground/ion trial enclosures. No ECP/finite basis, nuclear stability, adiabatic ionization or phase claim.

Pre-screened current 348 molecular active lower IDs (CSV snapshot in source.json) with no exact same-geometry different-charge ID match. Actual prior lower floors particularly H4 and CH+ too weak for elementary independent energy secant sign proof, and no same-geometry cation active source. Predeclared all4 actual H4 rectangles, two small actual BH/CH+ charge comparators and HHe+ prior vertical as calibration. Same fixed geometry with one fewer electron is a mathematical comparator, no invented official instance. All seven actual source pin8f93cdc52874c5da118c520485f6ce9b5d2eda16/live SHA-identical; all geometry/count/radius arithmetic reproduced. Existing HeH+ certified vertical [1.579384771056,2.022221861736], not improved here. Current physical ledger has HHe+ but no claimed earlier H4/BH/CH+ exact vertical endpoint (not exhaustive literature assertion). No new separate energy floor or upper.

## Theorem (fixed species addition)

Let H_m at fixed nuclei be Σ h_j+Σ_{i<j}v_ij, h=−Δ/2−Σ_A Z_A/|x−R_A|, v=1/|x−y|, total Z=Σ Z_A. Nuclei inside sphere radius r0 about some center, nuclear-repulsion constant common to all m and cancels. m current electrons, k of the species s to be added, E_m the inf in that fixed species sector. Require Z−m>0 for positive result. Spin-independent fixed finite charges, same form/operator domain after adding particle, no grand ensemble. All electron Coulomb potentials on full H² domain by standard relative Laplacian/Kato-Rellich (Hardy; Coulomb singularities relative bound zero); no density assumption. For every chosen shell and L with parameters below, if η>0, E_{m+1,s+1}≤E_m−η. This does not require preexisting ground eigenfunction or estimates of E_m.

Choose radial F(s)=(s−1)^2(2−s)^2 on 1≤s≤2, zero elsewhere. F and F' match zero endpoints, piecewise polynomial H²; compact support shell R≤r≤2R, R≥2r0 with R>0. Let f_i all normalized angular spherical harmonics l=0..L with same radial F(r/R), common spin s; M=(L+1)^2 orthogonal orbitals, P their projector. Normalized angular measure dΩ with standard harmonics; density sum Σ|f_i|²=Mρ_R(x) radial by addition theorem, ρ_R(x)=F(r/R)^2/(4π R³ I0), I0=∫F²s²=5/1386. Exact μ=E_ρ(1/s)=33/50, μ2=E_ρ(1/s²)=11/25, radial kinetic T0=∫(F')²s²/(2I0)=154/25. Average l(l+1)=L(L+2)/2 as exact weighted angular sum. Therefore M^-1Σ⟨f_i,h f_i⟩=[T0+μ2 L(L+2)/4]/R²−Z μ/R, by Newton spherical potential of shell exterior to all nuclei.

Need two uniform operator constants, independent of existing electron locations or localization. From F max1/16, for any y split |x−y|≤R and >R, integrate |x−y|^-2 over ball (4πR) and use total mass1 outside:
 ∫ρ_R(x)/|x−y|² dx ≤ (1+max F²/I0)/R²=C/R², C=1333/640<(29/20)².
Radial kinetic operator norm on the *radial ground-shaped orbital* equals sqrt[∫(sF''+2F')²/(4I0)]/R² =sqrt(3366/25)/R²<12/R². Since 1/s²≤1, angular part ≤l(l+1)/(2R²); orthogonal angular sectors imply ||(−Δ/2)P||≤[12+L(L+1)/2]/R². On shell each attractive nucleus distance ≥R−r0≥R/2, so ||hP||≤[12+L(L+1)/2]/R²+2Z/R. No singular nuclear attraction in this shell and no eigenfunction assumption.

### CAR addition and sign

On finite spin sectors write a_f† creation and a_f annihilation, canonical anticommutation incl different species. With an added electron in species s, [H,a_f†]=a_{hf}†+B_f† where
 B_f†=Σ_τ∫ f(x)v(x,y) a_s†(x)a_τ†(y)a_τ(y) dxdy.
The factor1/2 in V cancels the two equivalent contractions. This identity follows literally from moving a_f† through the even two-body word. Furthermore
 a_f B_f†={a_f,B_f†}−B_f† a_f,
 {a_f,B_f†}=Σ_τ∫ |f(x)|²v(x,y)n_τ(y) dxdy−∫ f(x)bar f(y)v(x,y)a_s†(x)a_s(y) dxdy.
The exchange quadratic has nonnegative expectation: diagonalize positive trace-class one-body density matrix γ_s, each orbital term is Coulomb quadratic of f times conjugate orbital; Coulomb positive definite by Gaussian mixture or Fourier 4π/q². Integrability for compact bounded f and trace finite; no sign claim for the remaining B_f†a_f term, bounded below by negative norm. Direct average over f ≤m μ/R, because for arbitrary y the shell angular Coulomb average at radius r is 1/max(r,|y|)≤1/r (Newton theorem). Existing electrons can be anywhere.

For normalized ψ in m-sector and density matrix γ_s trace k:
 Σ_i||a_{f_i}ψ||²=Tr γ_s P≤k,
 Σ_i||a_{hf_i}ψ||²≤k||hP||²,
 hence |Σ⟨ψ,a_{hf_i}†a_{f_i}ψ⟩|≤k||hP|| by Cauchy. The onebody commutator occupied correction divided by M thus ≤k||hP||/M, not k independent errors each of this size.
The adjoint of B_i† from (m−1)-electron sector (k−1 of species s) to m is B_iψ; its coordinate amplitude up to unit sign is √k ∫bar f_i(x)[Σ_{j=1}^{m−1} 1/|x−x_j|] ψ(x,X) dx for remaining coordinates X. This follows the standard √k creation/annihilation normalization and pair sum (each new–old pair once); no extra 1/2. For k=0, a_fψ=0 and this remainder identically zero. For k>0 Cauchy for x, then sum i before bound:
 Σ_i||B_iψ||² ≤ k ∫dX [∫Σ_i |f_i(x)|² (Σ_j v(x,x_j))² dx][∫|ψ(x,X)|² dx]
 ≤ k M (m−1)² C/R².
Here (Σ v)^2≤(m−1)Σ v², and radial conv bound is uniform in each x_j. In particular
 |Σ⟨ψ,B_i† a_i ψ⟩|/M≤ k(m−1)√C/(R√M).
This derivation bounds all possible opposite/same species correlations, no Hartree assumption. On finite sectors B_i† and B_i bounded for each f_i since compact smooth angular harmonics and convolution controlled; identities on smooth core extend to H² domain (a_f† products preserve H², Coulomb singularities map H²→L²). Onebody hf_i∈L².

Define rational coefficients
 a=(Z−m) μ−2Z k/M−(29/20)k max(0,m−1)/(L+1),
 b=T0+μ2 L(L+2)/4 + (k/M)[12+L(L+1)/2].
Combining signs gives average commutator expectation ≤−a/R+b/R², with no use of arbitrary exchange sign beyond positive-definite Coulomb and no use of true E_m.
Choose M>k (guarantees nonzero sum of addition norms), a>0, R=max(2b/a,2r0)>0. Set η=a/R−b/R²; if positive it gives strict gap. For unconstrained R optimum η=a²/(4b). No need existence of a ground state: choose normalized ψ in spectral window [E_m,E_m+ε] of H_m, so ||(H_m−E_m)ψ||≤ε, ψ operator domain. Then
 ⟨a_f†ψ,(H_{m+1}−E_m)a_f†ψ⟩ = ⟨ψ,a_f[H,a_f†]ψ⟩ + ⟨a_f†ψ,a_f†(H_m−E_m)ψ⟩.
The second term absolute ≤ε (creation contraction). Average over i ≤−η+ε. Sum occupied norm of additions /M is 1−Tr γ_sP/M ∈[1−k/M,1]. Variational principle E_{m+1}−E_m times that positive average norm ≤ shifted average. For ε<η divide average norm≤1 to infer E_{m+1}−E_m≤−η+ε, then ε→0. This is a statement about exact infinima, not a separate upper trial with known energy. Constant nuclear repulsion cancels.

## Scope and exact actual results

Balanced even final N and one fewer with (N/2,N/2−1) are minimal |Mz| sectors; spin-independent SU(2) every total spin irrep contains that minimal |Mz|, so in these actual instances the two fixed-species infima equal the unrestricted spin minima at their respective particle counts. No nonphysical cation basis or spin exclusion. The radius proof checks exact squared nuclear distances about midpoint for all four H4 rectangles (<2²); first nucleus center for BH/CH+ (<3²) and HeH+ (<2²). Use fixed N and k values, no ion geometry relaxation. L=0..100 exact predeclared finite grid, all nonpositive reserves archived, M<=k inadmissible; no optimization theorem outside grid. All selected R at unconstrained optimum >2r0.

* Four actual neutral H4 rectangles, m=3,k=1,Z4, L13 M196, R275728/2019: I_vertical≥4076361/2702134400 >.001508570780 Ha.
* Actual CH+ (ion of CH, total Z7, six electrons 3+3), vertical removal to same-geometry CH²⁺ (five electrons 3+2), m5,k2,L21 M484: I≥4941729/2206915975 >.002239201245 Ha.
* Actual neutral BH, Z6 m5,k2,L38 M1521: I≥77281681/448165286400 >.000172440131 Ha.
* Actual HeH+ prior calibration Z3,m1,k0,L0, gives99/1400≈.0707 Ha, much weaker than independently audited1.579384771056; retain nonwin, no update. Negative-ion control Z=m=1,k0 no positive a on any grid; no inference about H− binding. All six actual positive endpoints are small quantitative guarantees of vertical electronic ionization, not useful quantitative spectroscopy or best-known estimates, and no real molecular/nuclear binding conclusion. Already known qualitative theorem correctly credited. This result did not solve LiH neutral dissociation or ionization for ECP.

Hosted exact checker all rows, source geometry exact and controls. Independent peer pending, no VM/branch/public.
