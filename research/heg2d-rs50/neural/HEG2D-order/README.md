# Does the 26-electron square cell want a crystal?

**The best new lead is a second, short backflow layer.** The finite crystal controls stayed above the [compact reference](../HEG2D-coupled). The new layer lowered its estimate in six of six paired comparisons. The pooled change was −0.887 ± 0.435 µHa per electron. Without the most favorable run the mean is −0.506. This is a candidate for independent evaluation. No verifier score or phase identification is implied.

![Relaxation in the square cell, the distribution of order across models and six paired energy changes](comparison.png)

The problem is the 2D homogeneous electron gas at rₛ = 50, N = 26, with 13 electrons of each spin, a square cell and Γ boundary conditions. Energies and changes throughout are in **µHa per electron**. Negative changes favor the new candidate.

The most precise paired comparison comes from the [one-rate test](#one-rate-or-two). Scaling the old squared-field amplitude linearly with step strength beat quadratic scaling by 0.815 ± 0.135 at fixed nodes.

## What the extra layer buys

Use [state.py](order/layer/state.py) separately with [scaled_310052.npz](order/layer/scaled_310052.npz) or [scaled_685120.npz](order/layer/scaled_685120.npz). The underlying neural arrays are unchanged. Each additional step uses half of the same new displacement field, recomputed after the first step. A separate scalar amplitude uses the preimage of the new layer. For the six kernels and conventions of the [previous study](../HEG2D-coupled),

$$
D(x)=\sum_b p_b g_b(x),\quad x_{j+1}=x_j+D(x_j)/2,\quad
\log |\Psi'(x_2)|=\log|\Psi(x_0)|+a^T U(x_0)+4096 c\Vert D(x_0)\Vert^2 .
$$

The six new displacement coefficients, six pair coefficients and one square coefficient are shared by the two checkpoints. This moves the nodes and changes the amplitude together. The change of variables includes the Jacobian in the sampling weights. The Jacobian is absent from the wavefunction itself. The same Hessian bound as in the prior study gives 0.567 or less per new step. [Checks](order/layer/checks.json) cover forward versus inverse evaluation, like-spin exchange, periodicity, common translation, axis interchange, full log gradients and a smooth-input kinetic test of the new inverse. These are internal checks.

| Seed | Checkpoint | Compact reference | New layer minus compact | Weight fraction |
|---|---|---:|---:|---:|
| 644931 | 310052 | −19825.21 ± 2.26 | −2.795 ± 0.762 | .902 |
| 644932 | 685120 | −19821.92 ± 2.72 | −0.401 ± 0.681 | .910 |
| 645051 | 310052 | −19819.81 ± 2.46 | −0.382 ± 0.579 | .912 |
| 645052 | 685120 | −19818.22 ± 3.09 | −0.207 ± 0.759 | .899 |
| 645181 | 310052 | −19823.66 ± 2.64 | −0.570 ± 0.694 | .909 |
| 645182 | 685120 | −19821.95 ± 2.26 | −0.969 ± 0.608 | .912 |

The first four runs gave −0.946 ± 0.655. After seeing the scatter, we froze the two leading comparisons and ran the last two with twice the warm-up. These gave −0.769 ± 0.461. Pooled by checkpoint, the changes are −1.249 ± 0.775 and −0.526 ± 0.396. One seed contributes 53% of the total decrease. The two individual 200-sample halves of that run gave −3.86 and −1.74. The sign pattern is descriptive given the number of variants tried.

The direct compact mean is −19821.80 ± 1.12. The earlier mixture estimate was −19825.14 ± 1.61. Their separation is about 1.7 combined standard errors. Use the paired differences and keep the absolute estimates separate. In particular, adding this gain to the more favorable historical mean would give an unjustified precision.

## Which restrictions matter?

All displacement variants start from the same compact state. The independent kernel came from a regularized quadratic response on the two prior mixture draws (644611 and 644612). We used 0.05 times the clipped curvature diagonal and twice the log-weight covariance as penalties. We then refit the finite amplitude controls at fixed displacement using the same two training draws. See [response](layer_order.py), [fit](next_order.py) and [parameters](order/next.json).

| Added layer or contrast | Six-run paired change |
|---|---:|
| Independent displacement with pair amplitude only | −0.317 ± 0.510 |
| Same displacement with one tied square | −0.887 ± 0.435 |
| Same displacement with 21 angular coefficients, penalty 0.01 | −0.818 ± 0.450 |
| Same with penalty 0.001 | −0.914 ± 0.433 |
| Tied square minus pair-only | −0.570 ± 0.304 |
| Tied square minus 21 coefficients at 0.001 | +0.027 ± 0.034 |

## One rate or two?

This is the clearest architectural contrast. We restricted the second displacement to a scalar multiple t of the **previous** six-scale field, leaving the new depth unchanged. Projecting the same regularized response into that subspace gave t = 0.413987. All variants below use the same two steps of size t/2, so their nodes coincide. Let P be the previous pair log amplitude and Q its signed three-body log amplitude, including its old coefficient. Both are evaluated at the start of the added layer.

| Extra log amplitude | New scalars including t | Change vs compact |
|---|---:|---:|
| None | 1 | +4.998 ± 0.320 |
| t P + t² Q | 1 | +0.127 ± 0.359 |
| [t (P + Q)](order/linear) | 1 | −0.688 ± 0.487 |
| [0.36165 (P + Q)](order/single) | 2 | −0.758 ± 0.446 |
| [0.20498 P + 0.42718 Q](order/amplitude) | 3 | −0.779 ± 0.443 |
| [Refit all six pair coefficients and one square](order/tied) | 8 | −0.831 ± 0.451 |

The 13-scalar independent version beat the eight-scalar repeat by only 0.056 ± 0.167. The one-scalar linear rule trailed the independent version by 0.199 ± 0.148. These data do not establish equivalence. The controls in this section were designed after reviewing the six direct runs. They are exploratory even though all parameter fits use earlier draws.

**Linear minus quadratic scaling gave −0.815 ± 0.135 across six runs.** Both arms scale P identically. Only the weight on Q changes. The six individual differences were −1.193, −0.701, −0.527, −0.988, −0.489 and −0.991. A [separate replay](transfer_order.py) on four older split-state draws gave −0.945 ± 0.222 with lower overlap (weight fractions 0.383–0.465). These are development samples. They are excluded from the six-run estimate.

A possible explanation is to treat the squared field as a local contribution per unit path length. Under a subdivision into n equal increments, a sum of squared increments for a constant field is proportional to t²/n. An integrated squared field instead scales as t and survives subdivision. This motivates the linear arm. It does not prove a continuum law. The experiment measures two weights at one time and depth, and the amplitude is evaluated only once per layer. A decisive test would change both t and the number of substeps and accumulate the amplitude along each trajectory on independent chains.

## Crystal controls and classical geometry

An exactly equilateral triangular Bravais lattice cannot fit this square torus. Its reciprocal basis would need two integer vectors of equal squared length m with determinant √3 m / 2, impossible for nonzero integer m. The [enumeration](order/lattices.json) of the 42 index-26 subgroups reproduces the [previous collective-mode study](../mode-results). The four best orientations include one with reciprocal generators (3, −4) and (5, 2). The third short vector is (2, 6).

The oblique lattice has two unstable modes and the square lattice has eight. A separate unconstrained Ewald minimization from 64 uniform starts and 16 perturbed starts of each type found the same energy within 0.001 on all 96 attempts. This is evidence of a robust basin. It cannot establish global optimality. The best relaxed Hessian has two translation zero modes and no detected negative eigenvalue.

| Geometry | Classical potential | Pinned VMC | Translation-projected VMC |
|---|---:|---:|---:|
| Square | −22004.89 | −19737.31 ± 3.66 | −19751.65 ± 3.62 |
| Oblique | −22037.75 | −19750.69 ± 3.49 | −19765.02 ± 3.44 |
| Relaxed | −22048.89 | −19749.96 ± 5.28 | −19773.96 ± 6.97 |

The unstable pair has momentum (2, 1) and 99.86% transverse polarization. Its subspace accounts for 78.86% of the squared, centered minimum-image displacement from the oblique start in run 64. Relaxation lowers the classical potential by 11.146. The harmonic zero-point estimate adds 2229.11, leaving −19819.78. This omits exchange and anharmonicity and provides no variational bound.

The quantum controls have two determinants of periodic localized orbitals and a six-scale pair Jastrow. The squared distance is the sum of squared componentwise sines of π times the fractional separation, divided by π². The orbital width and six Jastrow coefficients were optimized for each structure in 16 iterations. Each uses one spin coloring, with the relaxed trial inheriting the oblique labels. These controls lack crystal-specific backflow and do not exhaust the possible spin or symmetry projections. Their ranking does not decide the ground-state phase.

We coherently summed signed determinant products over translations, using orbit-conditioned weights proportional to the squared sum divided by the sum of squares. For the two Bravais states the 12×12 grid covers a spin-preserving primitive cell. A 20×20 check on the same tenth of the draws shifted the oblique and square estimates by −0.102 and +0.033. For relaxed sites the 36×36 grid spans the whole cell on every eighth draw. Its grid convergence remains untested. Pinned estimates use all 24 × 400 samples per state. The projected relaxed estimate uses 24 × 50. The matched projection change for that state was −23.19 ± 1.36. The pinned baseline for that contrast is orbit-averaged on the subset. [Automatic differentiation](order/derivatives.log) independently checks the analytic kinetic energy on nine draws.

## How crystalline is the compact state?

We evaluated the charge structure factor $S(k)=|\sum_i\exp(2\pi i k\cdot x_i)|^2/26$ in final physical coordinates. Among nonzero integer orbits through squared radius 100, the highest square-symmetry average is 1.644 ± 0.017 at (5, 2), followed by 1.545 ± 0.018 at (5, 1). The aligned relaxed classical configuration has a peak near 25.2. Alignment and fluctuation averaging differ, so the two values alone do not measure a crystalline fraction.

The figure instead averages the three powers in each oblique orientation, takes the strongest of four orientations **per configuration**, then averages over samples. This selection inflates all four scores. It permits a like-for-like comparison to the sampled, pinned trial states. Compact gives 2.345 ± 0.024, relaxed 3.369 ± 0.080 and oblique 4.611 ± 0.094. The square state scores only 1.764 ± 0.021 on this specifically oblique test. These data do not determine long-range order.

A [polarization test](shear_order.py) uses both signs of each short reciprocal vector G. For each symmetry image, regress the complex products $\rho(G+q)\rho(G)^*$ on the two components of G. Here ρ is normalized by √26. Under a common translation every product gets the same phase. The squared moduli of the longitudinal and transverse projections of this two-component fit are invariant. Both signs cancel the constant term in a linearized displacement expansion. Averaging over square symmetries gives two scalar amplitude features without fixing the phase of a density wave. This is an exploratory test motivated by the classical spectrum.

## Fixed-node amplitude controls

For the local angular family we use four inverse squared ranges B = 20, 35, 60, 100, four pair sums and seven local harmonics per range. With fractional image displacement d, the features are

$$
F_{\ell B}=\sum_i\left|\sum_{j\ne i,m} e^{-B|d|^2}
[\sqrt B(d_x+i d_y)]^\ell\right|^2,\qquad \ell=0,\ldots,6.
$$

We sum the nearest image and eight neighbors, dropping exponents beyond 55. The vector model includes pair sums and ℓ = 1. The quadrupole adds ℓ = 2. The full model includes all seven harmonics. The table uses penalty 0.01. The [summary](order/summary.json) includes the 0.1 control. The code also checks the independently weighted two-scale path at nine points, the averaged divergence and squared gradient along its first eight steps, and orientation-selecting powers and triads.

| Fixed-node contrast | Runs | Paired change |
|---|---:|---:|
| Full local angular model vs compact | 6 | −0.133 ± 0.153 |
| Full vs vector | 6 | −0.103 ± 0.050 |
| Quadrupole vs vector | 6 | −0.033 ± 0.040 |
| Full vs quadrupole | 6 | −0.070 ± 0.016 |
| Separate coefficients at nine path points vs compact | 4 | +0.027 ± 0.029 |
| Divergence and squared gradient vs compact | 4 | −0.006 ± 0.008 |
| Combined oblique and square features vs compact | 4 | +0.157 ± 0.046 |
| Transverse sideband feature vs compact | 4 | +0.009 ± 0.010 |
| Both polarizations vs compact | 4 | +0.005 ± 0.010 |

Higher harmonics help relative to simpler angular fits. The comparison to the original state remains inconclusive. Multiple contrasts share data and no multiplicity adjustment was made. The path test varies two specific terms on the old trajectory. It is not a derivation of the empirical path coefficients.

## Prior work and interpretation

- [Kwon, Ceperley and Martin (1993)](https://doi.org/10.1103/PhysRevB.48.12037) studied backflow and three-body correlations in the 2D electron gas. [Holzmann et al. (2003)](https://arxiv.org/abs/cond-mat/0304165), equations 14–15 and 25, already motivate a squared field related to the backflow potential. Proportional fields in a common basis give a rank-one matrix. The earlier compact fit is a numerical compression result. It does not establish priority for that construction.
- In their convention the negative square in the effective potential enters the log amplitude with a positive sign. Our compact coefficient c = −1.314039 multiplies the square **in the log amplitude** at an inverse coordinate with independently fitted pair terms. These conventions and fitted models differ. The analogy does not fix our sign or normalization.
- [Taddei et al.](https://arxiv.org/abs/1501.02199) developed iterative backflow. [Holzmann, Bernu and Ceperley](https://arxiv.org/abs/cond-mat/0605513) give precedent for tensor correlations in quantum fluids. We make no novelty claim for shared fields, angular tensors, or the previous empirical response law.
- [Drummond and Needs](https://arxiv.org/abs/1002.2101) motivate the crystal test in the low-density regime. [Smith et al.](https://arxiv.org/abs/2405.19397) illustrate the role of commensurability and cell size. Their N = 56 cell and the thermodynamic limit are different problems from this square N = 26 calculation. We do not subtract their energies from these results.

## Sampling and replay

Each compact run has 24 independent chains with 400 retained states per chain, yielding 57,600 observations across the six runs. The two nested Metropolis corrections target the compact density in reference coordinates. We kept every second outer iteration after 800 iterations, or 1600 on the last two runs. The independent forward calculation recovered constant compact log weights within 4 × 10⁻¹³. The new trial energies are reweighted on those samples using the integrated kinetic estimator. Weight fractions are the ratio of squared mean weight to mean squared weight, before accounting for autocorrelation.

For each paired comparison the uncertainty takes the maximum of the chain influence error, leave-one-chain-out jackknife and block errors at 20, 50, 100 and 200 observations. At each pooling level we take the larger of propagated standard errors and scatter of the component means divided by the square root of their count. The six runs are grouped by checkpoint first, with equal weights. The reported errors are approximate one-standard-error diagnostics. Maximum rank and folded split R-hat values reach 1.033 for compact energy, 1.065 for the density correction, 1.078 for oblique order and 1.020 for the new-layer contrast. Slow structural mixing warrants longer independent runs. None of the fitted trials received a separate verifier evaluation here.

Run the following inside this directory in a checkout with sibling studies present. Python, NumPy and SciPy suffice for numerical replay. The figure also uses Matplotlib.

```bash
sha256sum -c --quiet SHA256SUMS
python replay_order.py
python plot_order.py
```

The replay recomputes the summary from per-chain observables and compares to the frozen JSON. To regenerate from raw draws use the [previous full regeneration environment](../HEG2D-coupled), with its caches and shared objects built, in a disposable Linux overlay. Copy this package into that working directory last. Preserve frozen fit files when comparing historical samples. The following is the computation order. The optional sampler replaces raw draws, and an independent regeneration can differ with compiler, seed stream or numerical libraries. Move the frozen summary aside before replaying a new fit.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=7
export JAX_ENABLE_X64=1 JAX_PLATFORMS=cpu
g++ -O3 -march=native -ffast-math -shared -fPIC compact_density.cpp scaled.cpp -o order/compact.so
g++ -O3 -march=native -ffast-math -shared -fPIC bond.cpp -o order/bond.so
g++ -O3 -march=native -ffast-math -shared -fPIC divergence.cpp -o order/div.so
python lattice_order.py
python relax_order.py
python soft_order.py
python crystal_order.py
python project_order.py
python run_relaxed.py
python check_order.py
python push_order.py
python peaks_order.py
python tensor_order.py
# python sample_order.py 644931 644932 645051 645052 645181 645182
python fresh_order.py 644931 644932 645051 645052 645181 645182
python cumulant_order.py
python star_order.py
python shear_order.py
python fit_order.py
python layer_order.py
python next_order.py
python series_order.py
python confirm_order.py
python repeat_order.py
python transfer_order.py
python export_order.py layer tied amplitude single linear
python verify_order.py layer tied amplitude single linear
python replay_order.py
```

The original reference and all new code here use Apache-2.0. Keep the sibling directories for the light replay. Run the full overlay only in a scratch copy.
