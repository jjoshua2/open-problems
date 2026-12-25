# Retaining the exact electrostatic ball-overlap defect in spin-dependent Hall–Post

Five strictly improved continuum lower energies, all total Hartree, not
accepted leaderboard scores or exact ground states:

| Instance (fixed N↑,N↓,ω) | Previous rigorous lower | New rigorous lower |
|---|---:|---:|
| 4,3,.28 | 8.924532512 | 8.95448644 |
| 5,3,.25 | 10.446859 | 10.48117789 |
| 5,3,.28 | 11.356729 | 11.39399938 |
| 6,3,.28 | 14.034244 | 14.06535150 |
| 6,3,3 | 89.129019 | 89.27491058 |

Original proof families were (i) oblate charge comparison, (ii) colored
Hall–Post radial pairs. Both saved with attribution. The new mathematical
structure combines them by keeping **exactly the short-range repulsion
discarded in the first inequality**, rather than counting all repulsion
twice. This gives material new moderate-N improvements; numerically
screened larger N, all unregistered where no meaningful gain. No claim of
global literature-best. Original Hall–Post relation established by
Kim & Zubarev arXiv:cond-mat/0109130, primary ellipsoid potential theorem
Di Fratta Proc R Soc A 472 (2016), arXiv:1505.04970, Theorem 2.1, and
classical-continuum quantum dot work Lieb, Solovej, Yngvason
Phys Rev B 51 10646, arXiv:cond-mat/9502024, all credited.
New proof is our particular finite combination and exact implementation.

Official raw source inputs fetched as Git blobs and preserved with QMBL
Apache license; hashes match QMBL pinned 8f93cdc52874c5da118c520485f6ce9b5d2eda16.
Model H = Σ_i[-Δ_i/2+ω²|r_i|²/2]+Σ_{i<j}1/r_ij, strict plane,
zero field, spin counts fixed. Actual source convention Ghosal et al.
Phys Rev B 76 085341 (2007), arXiv:cond-mat/0702666 Eq1; .28 cases
Reimann et al. corrected published table Erratum Phys Rev B 68 089901
(2003), Sec II explicitly ħω=.28 H*. Use ω below exact official/nominal
decimal by1e−10, safe by positive trap monotonicity. .28 source's rounded
3.32meV and effective Hartree11.86meV are approximate conversions, not
different nominal benchmark. No spin total or angular momentum assumed
beyond fixed projection.

## 1. Exact pair potential of smeared spherical charges

Let μ be normalized uniform 3D ball radius s centered at each planar
particle coordinate (subtract total CM). For two independent uniform
balls, displacement density is radial convolution. Dimensionless
x=|U−V|/s has radial probability
p(x)=3 x²(4+x)(2−x)²/16 for 0≤x≤2, zero beyond:
intersection volume of two balls at distance sx is
πs³(4+x)(2−x)²/12 (two spherical caps), multiply by squared density
9/(16π²s⁶) and radial measure4πs³x² dx. It integrates to1.
By Newton shell theorem its Coulomb potential at particle separation
r=sx equals s^-1 v(x), where
v(x)=x^-1∫_0^x p(y)dy + ∫_x^2 p(y)/y dy
=6/5−x²/2+3x³/16−x⁵/160 (x≤2),
v(x)=1/x for x≥2, continuous. At zero v(0)=6/5; smeared
self-energy half of that/s =3/(5s).
The exact scalar defect
d(x)=1/x−v(x)= (x−2)^4(x²+8x+10)/(160x)≥0 for0<x≤2,
zero outside; exact factorization, no numerical integration.
Thus for every configuration
Σ1/r_ij = Σ v(r_ij/s)/s + Σ d(r_ij/s)/s.

## 2. Comparison charge and residual oscillator

The first sum is bounded by positivity of 3D Coulomb energy
D(ρ−σ,ρ−σ)≥0 (ρ sum of all electron balls, σ uniform oblate
comparison charge mass n, axes R,R,cR). As in credited base
`BASE_ELLIPSOID_THEOREM.md`, its potential is globally ≥ the
interior quadratic A−B_xy r²−B_z z². With exact rational parameter
t, c=(1−t²)/(1+t²), e=2t/(1+t²), J=4 atan(t)/e,
X=(J/2−c)/e², Z=(2/c−J)/e², get
Σ smoothed pair + qω² Σ_i |r_i−CM|²/2 ≥
9 n²J/(20R) −3 n² s²(2X+Z)/(20R³)−3n/(5s),
provided qω²/2≥3n X/(4R³).
We exactly replay interval J,X,Z with one-sided alternating arctan
and rational operations in ellipsoid.py, not trust old stored numeric
endpoints. COM oscillator adds ω. Remaining internal kinetic and trap
are the same fixed-spin oscillator with squared frequency
ω_r²=(1−q)ω², plus actual defect Σ d/s. All terms accounted once.
Use previous ellipsoid witness q,t,R,s (verified again), no reoptimization
wins disguised as new physics.

## 3. Colored exact graph allocation

Allocate defect pair to one edge of spin class up-up,down-down,cross;
take nonnegative kinetic and trap fractions k_e,v_e. Pair Hamiltonian
−K Δ_r+V r²+d(r/s)/s in 2D relative coordinate, where
K=2k_e/n, V=v_e ω_r²/(2n). Spin equality imposes odd angular m, so
use |m|=1 lower; opposite-spin all m use m=0 lower.
As in `BASE_SPIN_PAIR_THEOREM.md`, graph Laplacian diagonal in
internal up, internal down, relative group CM with eigenvalues
u k_up+d k_cross, d k_down+u k_cross, n k_cross respectively.
Trap analogous. Remaining kinetic fraction α_up etc and trap β_up etc
nonnegative proven exactly through parameterization:
k_up=a_up(n−d k_cross)/u, k_down=a_down(n−u k_cross)/d,
all a and cross fractions in [0,1]; similarly trap.
Exact residual Pauli oscillator lower each same-spin internal group
(S_shell(u)−1) sqrt(ω_r² α_up β_up);
relative group CM sqrt(ω_r²(1−k_cross)(1−v_cross)).
The S_shell sum fills the oscillator orbitals and subtracts its independent
group CM ground using tensor-product argument in base proof. Overall
physical COM already accounted; no duplication of pair or oscillator.
For each fixed spectator coordinate the pair inequality holds as
quadratic form, no assumption of independent pairs.

## 4. Exact defect radial certificate

Scale r=s x, divide pair Hamiltonian by k=K/s². v=V s²/k,
g=1/(s k)=s/K. Radial factor x^m turns kinetic into
−(∂²+(2m+1)/x ∂). Choose positive f=exp(−A x²/2+∫b(x)dx),
A rational positive with A²≤v. Then local scaled energy is
2A(m+1)−b'−b²+2Axb+(v−A²)x²−(2m+1)b/x+g d(x).
Choose continuous piecewise cubic Hermite b on exact nonuniform radial
knots, dense near origin. Require x=2 explicit knot, b(0)=g/(2m+1)
for cusp cancellation. Multiply local energy−target by positive x:
an exact polynomial on every cell; on x≤2 add
g(x−2)^4(x²+8x+10)/160; outside no defect. First cell's removable
zero factor divided exactly. Verify nonnegative Bernstein coefficients
or exact subdivision (maximum depth2). Constant positive b on tail,
R_tail≥2, defect zero, local energy strictly nondecreasing since derivative
of −(2m+1)b/x positive and A²≤v. Verify tail at exact endpoint.
Integration-by-parts positive ground-state transform in radial form gives
rigorous lower (compact core, then closure). b continuous implies no
delta contributions. At m=0 origin cutoff has logarithmic zero
capacity; m1 regular form. No eigenvalue approximation enters proof.
Proposal numerical eigenproblem/ODE untrusted; failed tighter/cusp
and low-grid attempts recorded.

## 5. Exact replay

Run `python verify.py` (stdlib) in archive. Recompute every exact source
blob hash, spin/geometry/frequency, ellipsoid coefficients, graph fractions,
pair radial coefficients, exact interval proof, total lower bound and prior
gain. All five pass 6400 base Bernstein cells in 15 independent pair
radial certificates, maximum subdivision depth2. Outputs exact
certified_rows.json (rounded down to 1e−8). Independent auditor separately
checks actual geometry, graph operators and pair proof. Original numerical
proposal screen and nonwins archived separately; no discarded results
reported as certified.
