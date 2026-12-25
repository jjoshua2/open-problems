# H2 R10 fixed-separation lower: polynomial Krylov inverse, residual and parity-resolved energy

Original official Hchain/chain_2_O_R10_none, two hydrogen nuclei R=10 Bohr, fixed open continuum with N↑=N↓=1, nuclear repulsion +1/10. Source pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16, raw Git blob dafe8d464b069e7c3624cac6dd84a3ca989df737; unchanged original source/license. Parent independently audited two-sided proof archive SHA256 0d03f10de8f3c62ae3939d21f05a221a49d5e6155e1b70bd087e192a817bedd9. Its lower −1.006609229430 and upper −1.000006038198794. Parent complete proof copied PARENT_DISSOCIATION_PROOF.md and ORBITAL_SPECTRAL_PROOF.md; parent source, one-body spectral proofs, long trial polynomial data, and parent independent lower/upper replays bundled for reproducibility. 

New lower −1.002102416258, gain +0.004506813172 Ha over previous exact lower, removes ~68.19% of remaining distance to separated neutral −1 (and cumulative ~87.95% of original −1.017452070053 distance-to−1). Upper unchanged (deterministic correlated atomic dipole trial). Both separated neutral H ground energies −1/2 exact. Thus binding at **this fixed separation only**, D=−1−E, rigorous interval [0.000006038198794,0.002102416258] Hartree (6.038198794 to 2102.416258 µHa). Still much wider than actual weak binding; no equilibrium atomization or full dissociation curve claim. No new geometry or upper claim; no literature-best assertion.

## 1. Retain parity-specific one-body energy

Old parent used global h0=−.60059 for every low orbital. One-body odd parity floor ho=−.59991 rigorously verified alongside h0, and low rank-two threshold h1=−.3. Define Δ=ho−h0≥0, G=h1−ho>0. Let Π_o be full one-electron odd reflection parity projection (including high states), Q_low complement of true two low orbitals. Since h commutes parity, h≥h0+ΔΠ_o+G Q_low: in true low even/odd sectors respective floors valid, and in high even/odd sectors h≥h1 which bounds rhs. Sum both electrons, Q_low,1+Q_low,2≥Qtrue (complement of true product). Hence total electronic one-body ≥2h0+Δ(Π_o,1+Π_o,2)+G Qtrue. Original opposite spin product spatial sector exact; no restriction to global electronic exchange. 

As parent, trial even/odd one-body Rayleigh values and certified thresholds give fidelity defects eps, product rank-four projector distance²≤D²=2eps−eps². The parity projectors commute with approximate product projection P because each trial has exact parity. Weighted Cauchy gives GQtrue≥gQ−δI where Q=I−P, g=G(1−η)(1−D²), δ=G(1/η−1)D², η=1/10 rational. Parent fidelity formula still uses true h1−h0 or h1−ho in relevant parity, not reduced G approximation. Parity energy term contributes EXACT Δ N_o within P (N_o diag 0,1,1,2); its nonnegative contribution on Q dropped conservatively, no off-block coupling because commutation. This preserves small dissociation splitting energy that old lower discarded.

## 2. More complete bounded rational repulsion: Galerkin variational inverse

Parent 1/d≥2a/(a²+d²) (AM-GM); here choose a=10 Bohr. Scale A=d²/R², R=10; b=a²/R²>0, c=2a/R²>0, so bounded W=c(A+b)^−1≤1/d. Let S_n=P* A^n P in unnormalized product trial basis; embedding P here means four column vectors, Gram S0=S positive diagonal. All moments up to A^8 finite, exact. Let Y=Σ_{i=0}^k A^i P C_i, k=3, rational coefficient matrices chosen by numerical Galerkin then rounded. The exact lower does not require Galerkin optimality or approximate solving accuracy. With K=A+b positive multiplication, X=K^−1, variational inverse positivity:
 P* X P ≥ P*Y + Y*P − Y*K Y,
 since difference = (Y−XP)* K (Y−XP) ≥0 as a quadratic matrix. All columns in K form domain and K²? yes polynomial times exponential, all moments finite. Define T=P*Y, V=T+T^*−Y*A Y−bY*Y; then P*WP≥c V. This retains more repulsion expectation than inverse Jensen.

## 3. Complement coupling bound via exact Krylov residual

Residual E=P−K Y, true XP−Y=X E. Since K≥b, ||X||≤1/b. In matrix order (Q X E)^*(Q X E)≤E*E/b². QY Gram Y*QY=Y*Y−T* S^−1 T. Weighted Cauchy with θ=1/20:
 (Q X P)^*(Q X P) ≤ (1+θ)Y*QY +(1+1/θ) E*E/b².
Thus cross block squared norm as **matrix** bounded by C=c² times RHS. No unknown continuum inverse applied in final proof; residual coefficients E0=I−bC0, Ei=−Ci−1−bCi, terminal E_{k+1}=−Ck. Gram matrices formed exactly from S_n. Notice k=3 uses residual degree4, hence n≤8. Positive kernel W bounded, so on Q block gQ+W≥gQ. Exact finite sufficient Schur condition for gQ+ΔΠ_o pair+W≥t:
   c V + Δ S N_o − t S − C/(g−t) ≥0
with g>t, t=.09928 exact rational. Independent exact rational positive LDL verifies. Final total E≥2h0+1/R+t−δ, outward floor 1e−12. No overlap with old pair lower correction; this replaces it. Exact one-electron low-projector estimate remains same parent.

## 4. Exact higher separation moments

In azimuth-independent m=0 product trial, dimensionless A = u1+u2−2z1z2−2ρ1ρ2 cosχ with u=r_mid²/R²=(ξ²+η²−1)/4, z=z_mid/R=ξη/2, ρ²=(ξ²−1)(1−η²)/4. Odd cosine powers integrate to zero; mean cos^(2j)=binom(2j,j)/4^j, powers of ρ² become polynomial in ξ,η. Expand by multinomial; each term is product of exact one-body polynomial moments times scalar angular coefficient. Unnormalized true prolate measure proportional ξ²−η², polynomial-exponential radial moments factorial, finite angular monomials exact. Generator uses multinomial convolution on rational polynomial dictionaries. Independent checker uses repeated formal four-term expansion, azimuth recurrence, independent SymPy polynomial expansion and direct monomial integration; exact moment digests verify equality to generator but positivity independently computed, not hash proof. Raw exponent coefficients rational; no approximate integral. PSD matrix test recomputed and exact LDL pivots. Parent spectral and parent lower replay included before new proof, so source/one-body fidelity not merely assumed.

## 5. Negative/small refinement screens

Numerical degree1/2/3 Krylov with and without parity, positive two-resolvent alternatives retained as proposals in logs/json. Degree1 −1.0029704, degree2 −1.0023044, degree3 −1.0020889 numerical; selected exact degree3 conservative −1.002102416258. Extended degree4/5 single resolvent numerical only −1.0020279 and −1.0020161, <0.0001 further. Two-resolvent weights positive symmetric kernel family near ratios 1.2–2.4 (exploratory only; no new positivity certificate asserted for proposed multi-kernel): degree5 best numerical −1.0016556, ~0.000447 further but extreme residual weighting and higher moment conditioning, not pursued as exact result in this bounded round. Retain high moment data and scripts for future study. 
   
From clean extraction: sha256sum -c SHA256SUMS; python replay.py (Python standard library + SymPy); python replay_upper.py replays unchanged parent deterministic upper. Exact lower verification recomputes moments and all required parent spectral certs; no NumPy/SciPy needed except optional numerical screens/generator. 
