# Two orders of neutral binding from isolated pair response

[The whole-chain extension](HIGHER.md) retains the first collinear triple term and the next pair term with a uniform remainder of order N/R¹¹.

For the same continuum chain as the [finite calculation](../README.md), write
$D_N(R)=-N/2-E_0$ and $S_k(N)=\sum_{h=1}^{N-1}(N-h)/h^k$.
For all finite positive even N and all sufficiently large R, with a single constant C independent of N,

$$
D_N(R) \ge a_6 S_6(N)R^{-6}+a_8 S_8(N)R^{-8}-CNR^{-9}.
$$

The constants are **isolated-pair response forms** defined below. In particular, at fixed N,

$$
\liminf_{R\to\infty} R^8[D_N(R)-a_6 S_6(N)R^{-6}]\ge a_8 S_8(N).
$$

Use the exact response in the subtraction. Subtracting a rounded-down coefficient could make such a test vacuous. The bound includes the ends through S₆ even if N grows slowly. For any even N tending to infinity as R tends to infinity it gives
$\liminf R^6 D_N(R)/N\ge a_6\zeta(6)>6.611739728396$,
a small tightening of the [earlier 6.6117397274](../../certified-hchain-cluster-response/README.md).
Replacing S₆/N by ζ(6) in the second-order statement would require controlling the missing ends, e.g. N/R² tending to infinity.

This is one-sided. No equality, pair additivity beyond these trial orders, thermodynamic limit, or onset at R=10 or 15 follows. The [previous H₂ bracket](../../certified-h2-dipole-asymptotic/README.md) concerns actual limiting energies. The tighter numerical brackets below concern isolated response forms. No claim of novelty for the known dispersion constants is intended.

## Trial and uniform remainder

Use the two-atom operator K = h₁+h₂+1 with h the single-center hydrogen Hamiltonian. Let Φ be the product of the normalized atomic 1s functions. In the notation of the finite proof replace p by the bare vector x and keep q unchanged. Define

$$
b_3=\Phi x^T D_1 y,\qquad
b_4=-3\Phi[x^T D_2 q(y)-q(x)^T D_2 y],\qquad
a_{2j}=\langle b_j,K^{-1}b_j\rangle .
$$

These are the quadratic and cubic terms of the neutral interaction times Φ, by Taylor expansion of $|d\hat z+y-x|^{-1}$ with nuclear terms included. They lie in angular channels (1,1) and (1,2)+(2,1) respectively. K preserves each channel and is ≥3/4 there by the hydrogen n≥2 spectrum on both sites. Define $u_j=K^{-1}b_j$ within those channels.

Both responses are exponentially localized in the form norm. Indeed, with $w=\exp(\alpha\min(|x|+|y|,L))$, the angular channels are preserved. Testing against $w^2u$ gives
$\langle wu,Kwu\rangle=\Re\langle wu,wb\rangle+\|u\nabla w\|^2/2$.
The last term is ≤α² times the squared weighted norm. Choose 0<α<1/2 and use the gap, uniform boundedness of wb, and the infinitesimal form bound of the Coulomb potential (Hardy's inequality and Cauchy–Schwarz). This bounds both norm and gradient uniformly in L, proving the claim by restriction to growing balls. Thus cutting each coordinate smoothly and radially from one at R/8 to zero at R/4 costs exponentially little in H¹. Apply the same cutoff to each base 1s and renormalize the base.

In a block of M sites take the base product plus every single pair replacement by
$-u_3/d^3-u_4/d^4$ with these cutoffs, spectators unchanged. All different excited pairs are orthogonal, since each response has nonzero angular momentum at both sites. The norm squared is $1+O(MR^{-6})$. Antisymmetrizing like spins later preserves the quotient by disjoint supports.

The atomic cost of each excited pair is $a_6/d^6+a_8/d^8$ up to exponentially small relative-scale errors. The base coupling is minus twice that amount. To see this, the exact projection of the neutral interaction onto each of the specified angular channels agrees with its indicated Taylor term. On the supports $|x|+|y|\le d/2$, the Taylor series converges absolutely by the solid harmonic expansion. Each bidegree is separately harmonic in x and y since the Coulomb kernel is harmonic away from coincidence. All higher bidegrees are angularly orthogonal. Single-site atomic cross terms vanish. The exponentially small base cost per spectator is multiplied by at most the block norm squared.

Any pair interaction with a base diagonal on one site vanishes by spherical screening. The remaining quadratic interaction terms require equal excited pairs or two pairs sharing a site. On the supports, the mixed Hessian bound gives $|W_{ij}|\le C|x_i||x_j|/d_{ij}^3$. The uniform weighted moments above and Cauchy–Schwarz therefore give at most a constant times $d_{ij}^{-9}$ for identical pairs, or $(d_{ij}d_{ik}d_{jk})^{-3}$ for shared triples. The sums cost $O(MR^{-9})$ because inverse cubes in one dimension are summable. This includes the order at which three-site effects can first enter.

Take products of normalized consecutive blocks of length $2\lfloor R^3/2\rfloor$ and one shorter even remainder. Dividing by the block norm squared now changes the leading term by $O(MR^{-9})$. The one-site marginal is a base part plus a positive excited part whose first radial moment is $O(R^{-6})$, by summing squared pair weights over its partners. No base–excited coherences survive tracing out the partner. Thus each interblock interaction is bounded by $O(R^{-12}d_{ij}^{-3})$ using the mixed Hessian again. Summing gives $O(NR^{-15})$. Each cut omits at most $\sum_{h\ge1}h^{1-k}$ from Sₖ. The number of cuts is $O(N/R^3)$, finishing the uniform estimate.

## Numerical constants and exact check

The simple uncut p,q shape alone gives the restricted optima
$A_*=(13/8)^2/[2(87/32)(19/16)]$ and $B_*=(117/16)/(87/32+(3/2)(19/16))=13/8$.
Its coefficients are $6(13/8)^2 A_*$ and $10(117/16) B_*$, respectively. The latter multiplicity counts both orientations and relative angular weights 1, 1, 3. Allowing arbitrary radial response removes that restriction.

Run `python3 response.py` with Python 3.10+ and the standard library. The enclosures are

| Form | Lower | Upper |
|---|---:|---:|
| a₆ | 6.49902670540583931093 | 6.49902670540583990861 |
| a₈ | 124.39908358362234360366 | 124.39908358362234481158 |

Here is the reduction in [response.py](response.py). In angular degrees l,m take out Φ and the corresponding solid harmonics in the forcing. Their squared angular means after stripping radial powers are 2/3 for the dipole product and 1 for each mixed orientation (two orthogonal orientations). The remaining source is 1. In each coordinate use $L_i^{2l+1}(2r)$, the generalized Laguerre polynomial with ordinary normalization. With the radial weight $4r^{2l+2}e^{-2r}$ the inner product with 1/r is diagonal, entries $2^{-2l}d_i$ with $d_i=(i+2l+1)!/i!$. The shifted atomic action after factoring the solid harmonic and φ is $(i+l)L_i/r$ by the Laguerre equation. Multiplication by 2r gives

$$
2(i+l+1)L_i-(i+1)L_{i+1}-(i+2l+1)L_{i-1}.
$$

Search in a 32×32 product basis for z approximating the solution. Round coefficients to integers divided by $10^{35}$. Decimal search accuracy and convergence are immaterial to the certificate. With g the actual residual source minus Kz, the response lies between
$\langle z,b+g\rangle$ and that value plus $4\|g\|^2/3$, by completion of the square and the angular gap.

The exact checker forms every coefficient of $4rs\,g$ including the first outside indices, where s denotes the second radius. The lower expression uses the diagonal 1/r and 1/s weights. For the squared residual, the 1/r² inner product of indices i,j is $2^{1-2l}d_{\min(i,j)}/(2l+1)$ by expanding $L_i^{2l+1}=\sum_{a=0}^i L_a^{2l}$. This matrix acts in the quadratic form by squaring suffix sums with weights given by successive differences of d. Apply in both coordinates and restore the angular factor. The final growth check uses the first 1,000 terms of ζ(6) as a rational lower bound.

As a separate check, run `python3 audit_response.py`. This reuses only the candidate polynomials for the calculation. It expands them into powers of twice the radii, differentiates directly and evaluates the residual and variational forms with factorial moments. Both endpoints agree exactly with the Laguerre calculation before rounding in both channels.
