# O-03: winding wavevector varied independently of system size

**The spin peak follows the imposed wavevector, its height is kinematic, and
the cost per electron vanishes only because q_min does.** At fixed physical
q the bare singlet-winding cost stays finite (85 to 109 µHa/e at rs=32 from
N=16 to 256, heading for the eta=1 value 110.7), while at q_min it falls
26.0, 12.0, 6.8 µHa/e at N=64, 144, 256. The peak S_s(q)/N is 0.185 at
N=64 whatever multiplier m=1..6 is imposed (except the commensurate m=4,
below), on a jittered crystal and on a uniform fluid alike; off the imposed
wavevector it is 0.008-0.016. This is the control O-03 asked for: a
long-wave peak in this trial family is built in, at whichever q is imposed,
so it is not evidence for an intermediate phase.

## Method

Exact total-spin-zero projection of the bare winding theta_i = q.y_i
(y = x/rs, area pi per electron), using the sphere-quadrature identity in
the research-index library page `singlet-projection-energy`
(N/4+1 Gauss-Jacobi nodes in a^2, N/2+1 azimuths). Own implementation in
`run_o03.py`, validated against matching enumeration at N=4,6,8,10
(worst absolute difference 1.1e-13, including the S_s(0)=0 cancellation,
which holds to ~1e-12 in every run below).

Parent configurations are matched across m: the same configurations are
reused for every imposed q, so nodes/cusp content cannot differ between
wavevectors. Two ensembles in an n x n triangular supercell:

- jittered triangular crystal, Gaussian displacement sigma=0.15 per
  component in scaled units (rms displacement 0.11 lattice spacings);
- uniform fluid positions in the same supercell.

No motion map, no Coulomb covariance term Cov(E_L,W): this isolates the
kinematic spin-kinetic cost dE = K<T>/<W>, K=5e5/(N rs^2) µHa/e at rs=32,
and eta = 4 rs^2 dE/(5e5 q^2). The interacting trial of spinsector/
(eta=0.42 with a trained four-step motion map, cost 5.07 µHa/e at
128/rs32) has both extra ingredients; the bare cost here at N=64, m=1 is
26.0 µHa/e. Errors are delete-block jackknife (20 blocks) over independent
configurations. Seed 20261223. `results.json` has every number.

## Wavevector scan at N=64 (800 configurations)

q = m|b1|, |b1|=0.4762 in scaled units. Jittered crystal:

| m | eta | dE (µHa/e) | S_s(q)/N |
|---:|---:|---:|---:|
| 1 | 0.9400 ± 0.0001 | 26.02 ± 0.00 | 0.18504 ± 0.00001 |
| 2 | 0.9415 ± 0.0003 | 104.22 ± 0.04 | 0.18520 ± 0.00005 |
| 3 | 0.9442 ± 0.0008 | 235.18 ± 0.20 | 0.18522 ± 0.00009 |
| 4 | 0.5617 ± 0.0082 | 248.72 ± 3.62 | 0.31699 ± 0.00090 |
| 5 | 0.9513 ± 0.0017 | 658.19 ± 1.21 | 0.18549 ± 0.00024 |
| 6 | 0.9557 ± 0.0019 | 952.20 ± 1.89 | 0.18566 ± 0.00029 |

Uniform fluid: eta = 0.998-1.002 at every m (exactly 1 in expectation for
independent uniform angles, by the matching sum: each matching contributes
E[f_M^2]=(1/2)^{N/2} to W and N/4 times that to T/q^2), S_s(q)/N =
0.1847-0.1850 at every m.

S_s(k)/N at k = 0..6 b1, imposed m=1,2,3 (jittered crystal): the peak
sits at k=m b1 (0.185), S_s(0)=0, other k give 0.006-0.011, except the
supercell aliases k=(8-m) b1, which give 0.1378 for m=2,3: on lattice
sites e^{ik.R}=e^{-im b1.R}, and the jitter only partly decorrelates it.
The uniform fluid has no alias (off-peak 0.0154-0.0156 everywhere).
Anyone reading a peak at a second wavevector in a finite supercell should
check the alias first.

## Fixed physical q against q_min (jittered crystal)

Fixed q = 0.9523 (m=n/4); q_min = |b1| at each n. At n=4 the two coincide.

| N | eta (fixed q) | dE fixed q | dE q_min | S_s(q)/N |
|---:|---:|---:|---:|---:|
| 16 | 0.7719 ± 0.0012 | 85.45 ± 0.13 | 85.45 | 0.24422 ± 0.00017 |
| 64 | 0.9415 ± 0.0003 | 104.23 ± 0.04 | 26.02 | 0.18519 ± 0.00006 |
| 144 | 0.9736 ± 0.0002 | 107.78 ± 0.02 | 11.96 | 0.17485 ± 0.00002 |
| 256 | 0.9851 ± 0.0002 | 109.05 ± 0.02 | 6.81 | 0.17127 ± 0.00003 |

eta -> 1 and S_s(q)/N -> 1/6 as N grows: fits a+b/N give eta =
0.9988-3.63/N and S_s/N = 0.1661+1.248/N (residuals under 6e-4).
1/6 is the product-state value: <sigma_i.sigma_j>=cos(theta_i-theta_j)
averaged against e^{i(theta_i-theta_j)} gives 1/2, and S_s/N carries a
1/3 from the longitudinal projection. The original interacting singlet
gave S_s(q_min)/N=0.175 at N=128, between our N=144 value 0.1748 and the
1/6 limit, i.e. consistent with the kinematic value at that size.

## The commensurate exception

m=n/2 (m=4 at n=8) puts theta_i in {0,pi} on lattice sites: a collinear
balanced pattern, for which T=0 exactly and S_s/N=17/48=0.35417 at
sigma=0. Jitter melts it: eta = 0, 0.075, 0.289, 0.562, 0.863, 0.958 and
S_s/N = 0.354, 0.351, 0.339, 0.317, 0.259, 0.203 at sigma =
0, 0.05, 0.1, 0.15, 0.25, 0.4, while at m=1 eta stays 0.939-0.943 and
S_s/N stays 0.1850-0.1852 over the same sigma range. A wavevector that is
commensurate with the supercell in this way is a different trial, not a
point on the q^2 curve; F-109's high-wavevector costs should be read with
that in mind when the pattern is collinear on the parent lattice.

## Limits

Bare winding only: no motion map (which took eta 0.94 -> 0.42 in the
interacting trial), no Coulomb covariance, no parent determinant/Jastrow
position correlations beyond the two ensembles above, one supercell shape,
no twist variation of a parent determinant (a common angle shift is exact
invariance here, checked by S_s(0)=0). What this settles is the kinematic
part: peak location, peak height, eta(q) flatness, fixed-q versus q_min
scaling, aliasing, and the commensurate exception. Repeating the m scan
inside the interacting spinsector trial, with its motion map retrained or
frozen at each m, is the remaining step; the prediction from here is
S_s(q)/N near the kinematic value at every m and a cost following q^2
with the motion-reduced eta, unless the interacting state itself prefers
a wavevector.

Run: `python3 run_o03.py` (numpy/scipy; O03_QUICK=1 for a short pass).
