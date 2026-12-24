# Finite 2D Coulomb lower bound by three-dimensional isotropic shell smearing

This original lower-bound lane covers all 73 official HEG2D square/triangular Gamma instances at pinned QMBL commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16. It is a mathematical lower bound for the actual finite full-continuum Ewald Hamiltonian, not a variational upper or approximate projection. QMBL has no current lower-bound category. No official acceptance or globally strongest claim is made.

## Finite two-dimensional Ewald proof

Use actual QMBL Hamiltonian convention (RULES.md §12.1–12.2, exact blob in metadata.json): area Ω=π N r_s², v_E a mean-zero periodic 1/r Coulomb interaction restricted to the plane, with Fourier transform 2π/|q| at nonzero 2D reciprocal vectors, and self Madelung term N ξ/2 where ξ=lim_{x→0}(v_E(x)−1/|x|).

Let η be an isotropic probability measure in three-dimensional space supported on concentric spherical shells of positive radii no greater than 1. For X,Y independent η, define A=E[1/|X−Y|], B=E[|X−Y|]. Both are positive and finite for this witness. Scaling η by real R>0, the smeared interaction restricted to the 2D plane is φ_R(r)=E[1/|r+R(X−Y)|], with φ_R(0)=A/R.

For isotropic X−Y, averaging Coulomb over its direction at fixed distance d gives 1/max(r,Rd), by direct elementary angular integration (Newton's shell identity). Hence W_R(r)=1/r−φ_R(r) >=0 and vanishes for r>2R. Its integral over the physical 2D plane is exactly π R B: at fixed d the radial integral is
2π ∫_0^(Rd) r (1/r−1/(Rd)) dr = π R d.
This statement needs no 2D shell theorem; the isotropic smearing distribution and directional mean are three-dimensional, whereas the deficit integral is explicitly two-dimensional.

Periodize W_R on the same actual 2D lattice Λ and subtract its mean: D_R(x)=sum_{l∈Λ}W_R(|x+l|)−π RB/Ω. The smeared periodic kernel is v_R,E=v_E−D_R. Its mean is zero. For q≠0 its Fourier coefficient is nonnegative, because the planar Fourier transform of the smeared 3D Coulomb interaction is the projection integral
(1/(2π)) ∫_{R} [4π/(|q|²+k_z²)] |η_hat(Rq,Rk_z)|² dk_z >=0.
This follows directly by Fourier transforming the full 3D convolution and restricting the position coordinate to z=0. The kernel at nonzero planar q is therefore positive without introducing any physical out-of-plane electron degree of freedom. Our shell witness has radii bounded strictly away from zero, so |η_hat(k)|=O(1/|k|) and the projected coefficients are O(|q|^-3); the plane reciprocal sum is absolutely convergent. Consequently (1/2) sum_{i,j}v_R,E(r_i−r_j)>=0 from Fourier density-wave squares, including self terms, precisely on the given periodic cell.

Restore the original Ewald pair and self contributions. The identity at the origin is
ξ = v_R,E(0) − A/R + sum_{l≠0}W_R(|l|) − π RB/Ω.
Combining this with v_E=v_R,E+D_R for distinct pairs gives
E_pot = (1/2)sum_{i,j}v_R,E(r_i−r_j)
 + sum_{i<j}sum_l W_R(|r_i−r_j+l|)
 + (N/2)sum_{l≠0}W_R(|l|)
 − N A/(2R) − N² π RB/(2Ω).
The first three terms are nonnegative. The last term includes both the pair background and the self background, explaining exactly the N² factor rather than N(N−1). This remains valid for any cell and overlapping smearing shells. Thus
E_pot/N >= −A/(2R)−BR/(2 r_s²).
Optimize over R>0 at R=r_s*sqrt(A/B); the exact finite electrostatic lower is −sqrt(AB)/r_s. No infinite-volume limit, Ewald image truncation, or assumption of absent overlaps is involved. This is a finite pointwise potential inequality; it combines with the exact Pauli free kinetic minimum to lower-bound the full Hamiltonian.

## Rational witness and coefficient

For shells of radii r,s, direct angular integration gives E[1/|X−Y|] = 1/max(r,s) and E[|X−Y|] = max(r,s)+min(r,s)²/(3max(r,s)). Thus both moments are exact rational quadratic forms in shell probabilities. fit.py only proposes masses on radii i/128 and rationalizes them at denominator 10^10; the actual mathematical witness is the explicit nonnegative integer mass array in witness.json, whose sum is checked exactly. The optimizer is not required to reproduce the certificate. verify.py independently computes both moments with Fraction, encloses sqrt(AB) by integer square roots, and rounds its upper endpoint up to
C = 5553638227/5000000000 = 1.1107276454.
For comparison the uniform 3D volume ball has A=6/5 (self potential) and B=36/35 (mean interpoint distance). The latter follows from radial convolution density 3d²(1−3d/4+d³/16) on d∈[0,2]; direct integration gives 36/35. The uniform ball coefficient sqrt(216/175)=1.110984119727... is strictly weaker. The new exact witness improves this natural finite baseline at every density. A smaller coefficient means a stronger lower bound; we do not claim global optimality. No additional lower-bound publication or external write has been made.

## Exact physical geometry and Pauli filling

The actual QMBL geometry source is checks/heg-hf/hf.mjs at leaderboard commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16, blob 531d01dbb7116079a13a078ebe6e902175d59ad0. Its cellVectors definition specifies square [[1,0],[0,1]] and triangular [[1,0],[1/2,sqrt(3)/2]], then scales to the prescribed total area, and constructs reciprocal vectors from cell inverse. For square area Ω, k²=(4π²/Ω)(m²+n²). For actual 60-degree triangular primitive basis scaled to Ω, k²=(8π²/(sqrt(3)Ω))(m²−mn+n²). These follow from exact Gram inversion; no conventional-area assumption is used. The reciprocal metric lower bound outside [-M,M]² is (M+1)² for square or (3/4)(M+1)² for triangular by completing the square. The exact integer enumeration proves all occupied smallest k² values fit inside the chosen cube for each spin separately; closed shell is unnecessary. The independent audit_geometry.py reconstructs the actual reciprocal vectors by matrix inverse and compares all 73 free kinetic minima, including the four triangular instances.

Using exact spin counts, let K be the sum of the occupied integer metrics over both spins. Then T_min/N = 2π K/(N² r_s²) for square or 4π K/(sqrt(3) N² r_s²) for triangular. Pi is enclosed by exact rational Machin alternating series, sqrt(3) by integer-square-root bounds. verify.py computes
E0/N >= T_min/N − C/r_s
and rounds down to exact 1e-9 Hartree/electron increments. Every official instance's metadata, spin count, boundary and Gamma twist are checked. Total Hartree lower is N times the per-electron rational; both are recorded explicitly. Listed VMC comparisons are reported stochastic energy estimates, not certified upper endpoints.

## Reproduction and cost

Run python verify.py (standard library only, no optimizer/transcendental library needed); regenerate witness only if desired using python fit.py (SciPy, one CPU core). Independent audit uses NumPy and one CPU thread. The fit took under one second of CPU for 96 iterations; exact verification and all 73 rows took under two seconds in the cloud. No WSL or GPU used. Frozen manifest registry.json contains exact fractions, source blobs and comparison; metadata.json pins all official rows. See verify.log and audit_geometry.log.
