# Correlated compact noise preserving relative collective drift; generic ellipse obstruction
Source-only generic mathematical analysis, no catalogue/target evaluation or parameter sweep. Builds on compensated-Poisson direct moment SHA9c1ff915af4b808306c33f3fa88eea41a05d5bf1b6f7a9678f61d699e997cd4a and collective/adaptive noise v2 SHAbdf45df80c2d1486487552838ef42873aab8337587381f862eaa1d2ba1ecc7f7. New idea: common correlated anisotropic noise removes noise on pairs with identical drifts, and favorable covariance can reduce the local quadratic correction. The specific projected-ellipse family nevertheless has a rigorous generic bound obstruction; not a physical no-go.

## 1. One common random multiplier, exact periodic handling
At fixed configuration freeze b_i=g_i/q_i, x_i=τ b_i. Identify 2D vectors with complex numbers. Draw one common centered, compactly supported planar random scalar Z. Move each label by −x_i−x_i Z modulo periods. For oriented pair, deterministic mean shift d=−x_i+x_j, random relative difference exactly dZ (complex multiplication). Thus the random noise scales and rotates with relative displacement, not with absolute individual amplitudes. Common far drift of neighboring labels induces no relative noise. All own-label nonzero images receive the same shift and do not move relative to one another. Correlation across distinct pairs does not affect linearity of energy expectation. Bounded centered noise gives zero-mode-correct periodic Coulomb difference by the same Gaussian first-gradient/subtracted absolute remainder argument as the bounded disk proof: for each fixed X maximum relative drift bounded over all lifts, far O(r^-3) absolute sum after subtract initial physical gradient, finite near collision terms integrable for projected-ellipse density below. Background and regular self unchanged. No missing +2πs term because displacements have finite mean/second moment and the difference is the actual bounded random translation of periodic potential, not a replacement by bare pure-Poisson softening.

Let Z=(aU,bV), 0<a≤b, where (U,V) are first two Cartesian coordinates of a uniformly sampled unit sphere S² in 3D. Its planar distribution has density (2π ab sqrt(1−u²/a²−v²/b²))^-1 inside ellipse and zero outside: elementary projection of both hemispheres. Mean zero, covariance diag(a²/3,b²/3), finite moments. Its Coulomb potential everywhere finite: compare near any ellipse point after invertible linear map to circular projected-sphere disk (potential below). For relative d, noise ellipse long axis perpendicular to d, rotates by complex multiplication and scales by |d|.

A generic signed-pair sufficient schema would be, for every r≠0 and d,
  E[1/|r+d+dZ|]≤1/|r|−r·d/|r|³ +(α/2)dᵀH(r)d + C|d|²/|r|³,
where 0≤α≤1,C≥0 fixed. Summing with actual signed q metric gives classical descent coefficient B=α+2C (relative square positive remainder). Optimized step proves direct force moment constant 4B. Ideal leading .35997 requirement with u²H≤9 forces 4B<6.4, hence B<8/5. This schema is distinct from independent-label Poisson noise: identical drift pairs have no noise, and small-displacement angular covariance can favor signed cancellation.

## 2. Local quadratic covariance really can be favorable
At small d, exact second-order coefficient parallel to radial drift is 1+a²/3−b²/6, transverse is −1/2+b²/3−a²/6 (units |r|=1). This comes from deterministic Hessian and noise covariance rotated so horizontal is d; linear mean zero. Consequently necessary mixed-schema inequalities are
  C≥1−α+a²/3−b²/6,
  C≥−(1−α)/2+b²/3−a²/6.
E.g. a=1,b=2,α=0 balances both at C=2/3, so purely infinitesimal necessary B=4/3 is below 8/5. This explains why anisotropic common noise is not excluded by the previous small-amplitude independent-Poisson obstruction. But a global generic pair inequality must handle every finite displacement.

## 3. Exact circular projected-sphere potential
For a=b=s, projection density is 1/(2π s sqrt(s²−|y|²)). Its Fourier multiplier is sin(s|k|)/(s|k|): sample uniform sphere coordinate along k by rotational invariance, which is uniform on [−s,s]. With planar Coulomb Fourier 2π/|k|, radial inverse transform gives
  U_s(R)=1/s ∫_0^∞ J0(R k) sin(sk)/k dk.
For rigor use Abel factor e^(-ηk), η>0; differentiate in s the numerator sU_s. The Bessel Laplace identity ∫_0∞ e^(−zk)J0(Rk)dk=(z²+R²)^−1/2, Re z>0, follows by integrating the defining angular representation of J0 and elementary resolvent integral, with branch positive at real z. Thus derivative at η>0 is Re[(η−is)²+R²]^-1/2. For R>0 its η→0 limit is (R²−s²)^−1/2 for s<R, zero for s>R. Absolute domination by a constant times |s−R|^-1/2 on finite s intervals near R follows factorization [(η−i(s−R))(η−i(s+R))] and s+R≥R. Integrate derivative from zero to s, obtaining
  U_s(R)=arcsin(s/R)/s if R≥s, and π/(2s) if R≤s.
At R=0 use radial integral or ∫ e^-ηk sin(sk)/k = arctan(s/η), same limit. This represents actual finite Coulomb convolution (Abel regularization is positive Poisson smoothing, convergence at points of continuous potential, or direct radial integration and limiting dominated argument; at disk boundary local density is O(dist(boundary)^-1/2), 1/r singularity product is locally integrable). In particular U_1(0,1)=π/2. No protected source or external data needed.

For the ellipse major axis b perpendicular to d, no confocal potential formula needed. At boundary z=(0,b), compare each projected-sphere sample:
  |z−(aU,bV)|≤b sqrt(U²+(1−V)²)   since a≤b.
Taking inverse and expectation gives exact lower U_ellipse(0,b)≥π/(2b). This remains true even if a is very small; actual a>0 gives finite potential.

## 4. Uniform obstruction at one boundary pair
Scale d=(1,0), r=R=(−1,b), so shifted center z=(0,b), rnorm=√(1+b²). The claimed mixed generic pair upper would give 
  U_ellipse(z)≤ rnorm^-1 + rnorm^-3
       + (α/2)(3rnorm^-5−rnorm^-3) + C rnorm^-3.
Set y=b/rnorm∈(0,1). Multiply by b:
  b U_ellipse(z)≤ y[1+(1−y²)(1+C+α−(3/2)α y²)].
If B=α+2C<8/5, α≤1, then 1+C+α =1+(B+α)/2<23/10. Thus
  b U_ellipse(z) ≤ y(33/10−23y²/10).
The maximum on [0,1] has square 4(33/10)^3/[27(23/10)] (differentiate elementary cubic), strictly less than (157/100)^2 <π²/4 using π>3.14. But section3 gives b U_ellipse(z)≥π/2. Contradiction. This exact generic boundary argument excludes all a≤b projected-ellipse distributions with perpendicular major axis in the fixed common multiplier mixed-pair schema, including isotropic projected-sphere disk. It requires no numerical parameter fitting or actual configuration.

It does NOT exclude different anisotropic probability laws, spatially/state-weighted pair error, alternative deterministic collective maps, or correlated random mechanisms outside this generic pair schema. Common relative noise remains a valid architecture worth considering if a distribution with better finite-displacement majorant is found. No actual target or physical lower/phase/record claimed. Independent mathematical review required.