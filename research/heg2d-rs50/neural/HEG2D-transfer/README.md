# A transferable correction for the square 2D electron gas

> [!WARNING]
> All six default checkpoints exhibited an extreme compression mode in a later test. The gains below describe the sampled region only. Suspend use of these energy estimates pending repair and fresh sampling. [Evidence, equations and replay](../HEG2D-hierarchy).

The **same added layer**, using the [26-electron compact coefficients](../HEG2D-coupled), lowered the estimated energy in six square cells. It uses distances in units of the Wigner–Seitz radius and acts on the entire underlying wavefunction. Each system keeps its own previously trained baseline. The results test transfer of a correction. They do not establish a universal ground state, a phase assignment or an official score.

![Change in the estimated energy across six systems](transfer.png)

## Two systems predict a third

We held spin polarization fixed within each test. For the balanced gas we trained on 42 and 58 at rₛ = 50, then applied the result to 74 at the same density. For the fully polarized gas we trained on 21 at 75 and 37 at 40, then tested 37 at 75. The second test withholds a **combination** of size and density. Both values occur separately in training. Earlier discussions mentioned results at other sizes. These are held out of the fit, not blind leaderboard instances.

Below, Δ is corrected minus baseline in µHa per electron with one estimated standard error. Negative favors the correction. SJB49 is the extended Slater–Jastrow–backflow baseline. NJ includes its neural Jastrow. The first screen used SJB49 throughout. The fresh runs used independent random starts, the same frozen corrections and the stronger NJ states where available.

| Target and baseline | Fixed 26-electron rule | Fit on two systems | Fit minus fixed, paired |
|---|---:|---:|---:|
| 74, rₛ 50, SJB49 | −12.42 ± 2.97 | −13.17 ± 3.24 | −0.75 ± 0.38 |
| 74, rₛ 50, SJB49, fresh | −15.30 ± 2.87 | −16.42 ± 3.19 | −1.11 ± 0.41 |
| 37 polarized, rₛ 75, SJB49 | −1.92 ± 0.47 | −1.82 ± 0.52 | +0.10 ± 0.08 |
| 37 polarized, rₛ 75, NJ, fresh | −2.30 ± 0.59 | −1.85 ± 0.63 | +0.44 ± 0.07 |

The two other fresh runs gave **−8.66 ± 1.10** with the fixed correction on 42 with NJ at 50 and **−4.09 ± 1.40** on 37 polarized with SJB49 at 40. Those system labels participated in fitting the two-system versions. None supplied numerical training data for the fixed coefficients. Separate comparisons to another agent's private refits would require their precise states, implementation and samples.

## The unit change

Let x = R/L be fractional coordinates, L = rₛ√(πN), d the periodic fractional separation including an image, and b one of (0.65, 1, 1.6, 2.5, 4, 6.5). Define

$$
G_b(d) = \exp[-4\pi^2 b(N/26)|d|^2]
       = \exp[-(4\pi b/26)|R_{ij}/r_s|^2].
$$

At N = 26 this is the original Gaussian. Without the N/26 factor the range in units of rₛ grows as √(N/26), about 1.69 at 74. The pair sums include each unordered particle pair once per image. The vector sum uses d pointing from j to i. All sums include periodic images within the stated numerical truncation.

$$
U_b=\frac{4\pi}{26}\sum_{i<j,\,m} G_b(d_{ijm}),\qquad
D_i=-\frac{\pi}{156}\sum_{j\ne i,\,m,b}p_b G_b(d_{ijm})d_{ijm}.
$$

$$
A(x)=\sqrt{r_s/50}\left[\sum_b a_b U_b(x)
-5382.3052377\frac{N}{26}\sum_i |D_i(x)|^2\right].
$$

The N/26 multiplying the square converts fractional displacement squared to spacing units, since L²/rₛ² = πN. The velocity and pair coefficients p and a are frozen in [state_transfer.py](state_transfer.py). The eight subdivisions below integrate **one compact map** over total time 1. They keep the estimated one-step derivative norm below 0.705 for all tested cases. This is different from the eight extra Coulomb steps in [HEG2D-balance](../HEG2D-balance), which used total time 1.6. The older compact implementation used three subdivisions at 26.

$$
x_0=x,\quad x_{k+1}=x_k+D(x_k)/8,\quad
\Psi_{new}(L x_8)=\Psi_{base}(Lx)\exp A(x).
$$

Every determinant, Jastrow and neural term in the baseline sees the **same preimage** x. The amplitude is evaluated once at the input. No extra power of the determinant of the coordinate Jacobian goes into the amplitude. That determinant enters the integration measure when sampling the input. The output-space JAX evaluator inverts the map and differentiates implicitly. Moving only determinant coordinates describes a different trial state. We did not reproduce that variant or the other agent's full5 runs.

### What is known and what is inferred

- [Kwon, Ceperley and Martin (1993)](https://doi.org/10.1103/PhysRevB.48.12037) discuss backflow and squared vector correlations in 2D. [Taddei et al.](https://arxiv.org/abs/1501.02199) study iterated backflow. The test here concerns one way to scale and transport those ingredients.
- In coordinates z = R/rₛ the kinetic term scales as rₛ⁻² and the interaction as rₛ⁻¹. For Coulomb curvature proportional to rₛ⁻³, a local oscillator has frequency proportional to rₛ⁻³ᐟ². Its Gaussian exponent at fixed z therefore scales as √rₛ. This motivates the factor on A. See the [harmonic expansion for a Wigner crystal](https://arxiv.org/abs/2103.01622). Neither a crystalline phase nor an exact exponent for this residual follows from the argument.
- The fresh density scan replaces √(rₛ/50) by (rₛ/50)^α. At 40, α = 0 costs 0.59 ± 0.13 compared with ½. At 75 with NJ, the same change is −0.007 ± 0.081. The lowest point estimates among the five choices occur at ½ and ¼ respectively. The baselines differ. We cannot identify a universal power from these data.

## What mattered in the first screen

| N and rₛ | Original box units, full map | Spacing units, full map | Spacing amplitude alone |
|---|---:|---:|---:|
| 42, 50 | −11.01 ± 2.02 | −9.89 ± 1.41 | +36.78 ± 1.11 |
| 58, 50 | −0.71 ± 2.85 | −7.53 ± 1.59 | +38.61 ± 1.26 |
| 74, 50 | +1.19 ± 7.07 | −12.42 ± 2.97 | +32.25 ± 2.37 |
| 21 polarized, 75 | −0.95 ± 0.36 | −1.46 ± 0.45 | +21.09 ± 0.37 |
| 37 polarized, 40 | −3.78 ± 1.70 | −4.63 ± 1.33 | +51.15 ± 0.93 |
| 37 polarized, 75 | −1.00 ± 0.59 | −1.92 ± 0.47 | +21.24 ± 0.44 |

The box-unit comparison keeps the same eight subdivisions and uses the original unscaled amplitude. At 50 only the size scaling changes. At other densities the exponent changes too. For 74, the weight overlap fraction rises from about 3% to 23%. Treat the box estimate as unreliable. The amplitude-only column omits the coordinate map entirely. It is a diagnostic and does not test determinant-only backflow.

## How the two-system fit works

The six motion coefficients stay fixed. We learn seven amplitude coefficients, six pair weights plus the multiplier on the signed squared term. At fixed map y = T(x) and J = ∂y/∂x, let u be ∇log|Ψbase|, F the seven features, B their gradient columns, and A = F·θ. The change of variables has weight w = det(J) exp(2A). Integration by parts gives the weighted energy integrand per particle

$$
E_0+\frac{\|J^{-T}(u+B\theta)\|^2-\|u\|^2-u\cdot\nabla\log\det J-2u\cdot B\theta}{2NL^2}
+\frac{V(y)-V(x)}{N}.
$$

E₀ is the original local energy per particle and V is total bare periodic Coulomb energy. Write this as e + M·θ + θᵀKθ. At θ = 0 define b = Cov(e,F) + ⟨M⟩/2 with normalized determinant weights. Average b and ⟨K⟩ across the two training systems with factors rₛ/50. Solve (K̄ + 0.001 diag K̄) θ = −b̄. This is one linear-response step with a positive kinetic metric, not an exact minimization. The subsequent energies include the full exponential reweighting. [Saved moments](data/moments.npz) reproduce [all coefficients](data/models.json).

A secondary amplitude-only trial adds 21 squared angular moments, orders 0 through 6 at three widths. A common fit to all four training systems improved the fresh 74 SJB49 estimate by 1.60 ± 0.30, with no resolved benefit at 37 with NJ. The full transport layer gave a larger gain here. Treat the extra comparisons as exploratory.

## Checks and limitations

Each first-screen sample has 32 chains initialized from the checkpoint, 1,200 warmup iterations and 320 retained draws per chain at stride 16. The transport screen uses every other saved draw, giving 5,120 configurations per system. The four fresh ensembles used random initial positions, 2,400 warmup iterations and all 10,240 retained configurations each. A Gaussian move updates every particle. Where both spin species occur, an opposite-spin position swap is also tried every four iterations. No held-out system was used in the normal equations for its correction.

Differences use paired self-normalized weights. Uncertainty is the largest of the chain, batch and delete-one-chain jackknife estimates. Training uncertainty and systematic errors are excluded. For fresh 74 the fixed trial has 23.4% weight overlap, a largest weight of 0.37%, baseline energy split R-hat 1.034 and paired influence split R-hat 1.012. Partial mixing and finite-sample bias remain plausible. The next test is **direct output-space scoring at 74** with longer chains and multiple initializations. All numbers here are research estimates from sampling the baseline.

- An independent full log Hessian on 2,560 fresh 74 configurations gave −14.77 ± 2.84. Integration by parts on exactly those samples gave −15.04 ± 3.30. The paired estimator difference is +0.28 ± 1.19. [hessian.py](hessian.py) propagates the Hessian through all eight steps.
- [verify.py](verify.py) checks the physical-coordinate JAX implementation against the forward calculation. On all four fresh cases, inverse coordinate error was below 4 × 10⁻¹⁶, log error below 3 × 10⁻¹² and gradient error below 10⁻¹¹. Tests include same-spin exchange, periodic wrap and translation. A signed finite-difference Laplacian at one 74-electron point agreed with the propagated local energy within 0.0011 µHa/e.
- [tests.py](tests.py) checks derivatives and estimates a per-step contraction bound from pair Hessian eigenvalues and the complete-graph Laplacian. Periodic image sums use shifts −2 through 2 on each axis. The compiled radial and angular kernels also truncate exponents beyond 45 and 52 respectively. The 256-grid Ewald residual and the periodic image truncations are numerical approximations. The smooth coordinate map can alter the exact baseline cusp. No cusp preservation or official verification is claimed.

## Use and reproduce

The [SJB source branch at 721d64c](https://github.com/jjoshua2/open-problems/tree/721d64cbb833317e24d11cc24c0058c878fa7cd6/qmbl-heg2d-sjb) supplied the included instances, checkpoints, heg2d_sjb.py, nj.py, state_ext_lean.py and state_ext_nj.py under Apache-2.0. The 37-at-75 screen uses training/square_37_P_37_0_75/sjb_state.npz, the pre-neural checkpoint. The 42 screen uses the sjb49 directory. The fresh runs use the default states. The net effect is relative to these baselines.

Use [state_transfer.py](state_transfer.py) with the adjacent state_ext files. Enable x64 JAX. For 74, call build(instance) with [the 74 parameters](states/square_74_P_37_37_50/params.npz). For 37 at 75 or 42 at 50 with neural parameters call build_neural(instance). The state takes a dictionary of arrays and a batch of flattened coordinates in bohr, spin up first. The adapter implements the fixed correction only.

The short replay needs Python, NumPy and SciPy. The [first screen](data/results.json) and [fresh estimates](data/replication.json) come from the saved series. Stored moments recover the fits. The replay does not require retraining, compiled extensions or the raw coordinate caches.

```bash
sha256sum -c --quiet SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python replay.py
python repeat_replay.py
python plot.py  # optional, requires Matplotlib
```

For full regeneration use a disposable copy with a C++ compiler, Numba and CPU JAX. Regeneration replaces series, and random trajectories can change across builds. The two replay commands with --write refresh the summaries. Raw draws and large response matrices are regenerated locally.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export JAX_ENABLE_X64=1 JAX_PLATFORMS=cpu
g++ -march=native -O3 -ffast-math -fPIC -shared radial.cpp gridn.cpp -o radial.so
g++ -march=native -O3 -ffast-math -fPIC -shared harmonics.cpp -o harmonics.so
python tests.py
bash sample.sh
python transport.py
python angular.py
python fit.py
python replay.py --write
bash fresh.sh
python confirm.py
NUMBA_NUM_THREADS=1 python hessian.py 74_P_37_37_50
python repeat_replay.py --write
python verify.py 37_P_37_0_75 42_P_21_21_50 37_P_37_0_40 74_P_37_37_50
python plot.py
```
