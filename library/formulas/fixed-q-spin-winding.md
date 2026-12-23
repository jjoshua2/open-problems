---
title: Spin peak and cost of a winding singlet at fixed wavevector
origin: ours
source:
models: HEG2D
status: derived
checked_how: exact sphere quadrature against matching enumeration at N=4,6,8,10 (worst 1.1e-13) and S_s(0)=0 to 1e-12; N=16-256 scans on matched jittered-crystal and uniform-fluid configurations, Muse 2026-12-23 (O-03)
code: singlet-projection
experiments: O-03, V-001, F-109
carries_to: Hubbard, tJ
carry_tried: no
added: 2026-12-23, Muse
---

For a bare winding $\theta_i=q\cdot y_i$ projected on total spin zero
(see [singlet-projection-energy](singlet-projection-energy.md)), with
$\eta=4r_s^2\Delta E/(5\times10^5q^2)$ the spin-kinetic cost in units of
the bare gradient cost:

$$\eta(q,N)\to1,\qquad S_s(q)/N\to\tfrac16\qquad(N\to\infty,\ q\ {\rm fixed})$$

$$\Delta E=\eta\,\frac{5\times10^5q^2}{4r_s^2}\ {\rm \mu Ha/e},\qquad
S_s(k)/N\approx0\ \ (k\ne\pm q\ {\rm mod\ supercell})$$

**Symbols:** $q$ imposed winding wavevector in inverse scaled distance
($y=x/r_s$), $N$ electrons, $S_s(k)/N$ longitudinal spin peak as in
spinsector/deep.py `spin()` (peak numerator over $3N^2$), $\Delta E$ spin
kinetic cost over the polarized parent, before any motion map or Coulomb
covariance term.

**Holds when:** bare winding on matched parent configurations. Measured
(O-03): eta flat in the multiplier m=1..6 at N=64 (0.940-0.956 jittered
triangular crystal, 0.998-1.002 uniform fluid; exactly 1 in expectation
for independent uniform angles by the matching sum), S_s(q)/N=0.185 at
N=64 for every m, off-peak 0.006-0.016. At fixed q=0.9523, eta =
0.772, 0.941, 0.974, 0.985 and S_s(q)/N = 0.244, 0.185, 0.175, 0.171 at
N=16, 64, 144, 256 (fits eta=0.9988-3.63/N, S_s/N=0.1661+1.248/N).
1/6 is the product-state value: $\langle\sigma_i\cdot\sigma_j\rangle=
\cos(\theta_i-\theta_j)$ against $e^{i(\theta_i-\theta_j)}$ averages 1/2,
times the 1/3 longitudinal factor. At q_min the cost per electron falls
like 1/N only because q_min does; at fixed q it stays finite.

**Two finite-cell traps:** (1) alias peak at k=(n-m)b1 in an n x n
supercell, S_s/N=0.1378 for imposed m=2,3 at n=8 on a jittered crystal,
absent for uniform positions. (2) Commensurate m=n/2 puts theta in
{0,pi} on lattice sites, a collinear balanced pattern with T=0 exactly
and S_s/N=17/48 at zero jitter; jitter melts it (eta 0.562, S_s/N 0.317
at sigma=0.15, N=64) while generic m is unchanged.

**In the code:** [research/o03-fixed-q/run_o03.py](https://github.com/jjoshua2/open-problems/blob/510f221cb06305a570f80fa630b446b950b6703a/research/o03-fixed-q/run_o03.py) on branch o03-fixed-q-winding-muse, results in the same folder. A motion map changes eta (0.42 in the interacting trial, [spin-angle-and-stiffness](spin-angle-and-stiffness.md)); whether it changes the flatness in m or the peak height is untested.

**Other problems** (our inference, not tested): a spiral/winding trial on a lattice model should show the same kinematic peak at the imposed wavevector with height set by the spinor texture, so a peak there is likewise not order evidence without a fixed-q, varied-size control.
