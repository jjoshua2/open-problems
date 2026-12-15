# How should the squared field scale when backflow repeats?

**Linear scaling won in all four new runs and all six earlier runs.** At the original strength, the new estimate for linear minus quadratic was **−1.033 ± 0.130 µHa per electron**. The trial states in this comparison have identical nodes. The result survives varying both strength and depth. Updating the amplitude continuously along the path gave no further benefit over evaluating it at the start.

**The candidate to sample directly is [full5](path/full5).** It repeats the same field for five steps of size 0.2 and reuses the full original amplitude once. It adds no fitted parameters to the compact wavefunction. On four fresh compact samples the paired energy was **2.767 ± 0.997 µHa/e lower** than the compact reference and **1.705 ± 0.687 lower** than the independently fitted [second layer](../HEG2D-order/order/layer). This longer sweep is exploratory. No official verifier evaluation was performed.

![Ten paired tests of the squared-field rule and two four-run comparisons of amplitude and path strength](comparison.png)

## Four new runs

Energy changes below are in µHa per electron. Negative favors the first model. Errors are approximate standard errors. Each row uses 9,600 retained states. The independent layer and the historical repeat are both frozen from [the previous study](../HEG2D-order). Each is compared to compact, except in the final column.

| Seed | Checkpoint | Independent layer | Historical linear | Five steps | Historical linear − quadratic |
|---|---|---:|---:|---:|---:|
| 646311 | 310052 | −0.455 | −0.700 | −1.673 | −0.805 |
| 646312 | 685120 | −1.872 | −1.765 | −3.772 | −1.264 |
| 646313 | 310052 | −1.014 | −1.693 | −3.450 | −1.133 |
| 646314 | 685120 | −0.904 | −0.967 | −2.172 | −0.928 |
| Pooled | Both | −1.061 ± 0.380 | −1.281 ± 0.395 | −2.767 ± 0.997 | −1.033 ± 0.130 |

Across ten runs, the historical repeat gave −0.925 ± 0.311 versus compact. The independent layer gave −0.957 ± 0.282. The paired difference was +0.032 ± 0.135. A separately fitted field has no resolved advantage here. The linear-minus-quadratic result was −0.902 ± 0.094. Removing any single run left the simple nine-run mean between −0.948 and −0.862.

## Scaling and quadrature answer different questions

Each entry below is a paired difference at identical final coordinates. We tested three step sizes at each strength. The first numeric column gives the range of the three point estimates, with the most negative first. The last three use step size 0.1.

| Strength | Steps | Linear − quadratic range | Linear − quadratic | Integrated rate − squared increments | Trapezoid − initial linear |
|---|---|---:|---:|---:|---:|
| 0.2 | 1, 2, 4 | −0.522 to −0.507 | −0.517 ± 0.091 | −0.659 ± 0.104 | 0.000 ± 0.003 |
| 0.4 | 2, 4, 8 | −1.059 to −1.018 | −1.045 ± 0.128 | −2.430 ± 0.198 | +0.028 ± 0.014 |
| 0.6 | 3, 6, 12 | −1.012 to −0.954 | −0.992 ± 0.134 | −5.238 ± 0.313 | +0.100 ± 0.034 |

The squared field appears useful at a weight proportional to total displacement strength. Actually integrating the changing field along the path made the estimate a little worse at t = 0.6. The evidence supports an inexpensive initial-coordinate rule in this cell. It does not establish a continuum law.

## How far to repeat the field

| Strength | Steps | Full pair rate vs compact | Two-thirds pair rate vs compact | Minimum full-rate weight fraction |
|---|---:|---:|---:|---:|
| 0.2 | 1 | −0.650 ± 0.202 | −0.664 ± 0.207 | 97% |
| 0.4 | 2 | −1.241 ± 0.383 | −1.286 ± 0.395 | 91% |
| 0.6 | 3 | −1.798 ± 0.576 | −1.857 ± 0.571 | 82% |
| 0.8 | 4 | −2.316 ± 0.780 | −2.350 ± 0.741 | 71% |
| 1.0 | 5 | −2.767 ± 0.997 | −2.724 ± 0.917 | 61% |
| 1.2 | 6 | −3.110 ± 1.226 | −2.930 ± 1.129 | 52% |

The extra sixth step gave −0.344 ± 0.257 compared with five. We prefer five for the next test because it reuses the compact amplitude exactly, retains better overlap and costs one fewer inverse step. No optimum has been established. The two-thirds pair rate looked promising on the six development runs, but its advantage was unresolved on fresh samples. At five steps reduced minus full was +0.043 ± 0.147.

**Sensitivity.** The five-step result was −1.386 ± 1.230 on the six development runs and −1.938 ± 0.774 across all ten. On the four new runs, a separate variance-control analysis gave −2.097 ± 0.986. Every delete-one-chain estimate for five steps stayed negative, but the second half of seed 646314 gave +0.50. The weight fractions measure overlap before autocorrelation. Maximum split diagnostics reached 1.057 for the sampling correction, 1.028 for compact energy and 1.021 for the five-step contrast. Absolute compact energies ranged from −19827.02 to −19813.91 across the four runs. Their pooled estimate was −19820.85 ± 3.45. Avoid adding the paired gain to a more favorable historical baseline.

**Next experiment.** Sample a compact/full5 mixture and a separate full5 ensemble. Freeze full5 and [full6](path/full6) before looking at the next energies. Use both checkpoints, monitor structural mixing and compare integrated and pointwise kinetic estimates. The reported standard errors do not cover model selection or all shared systematic effects.

Use the state adapter with one checkpoint at a time. The package also contains [two fitted rates](path/two), [three reduced steps](path/reduced3) and [five reduced steps](path/reduced5). Every adapter was checked on both checkpoints.

## What changed

This is the 26-electron, spin-balanced square torus at Γ and rₛ = 50. All arms start with the same [compact reference](../HEG2D-coupled/coupled/motion). Its frozen six-kernel field D, pair log amplitude P and signed square Q = −1.314039 × 4096 ‖D‖² are reused. For total strength t and n steps, h = t/n and

$$
x_{j+1}=x_j+hD(x_j),\qquad \log|\Psi_{new}(x_n)|=\log|\Psi_{compact}(x_0)|+A.
$$

At given t and n the following amplitudes leave the nodes identical. Constants in P cancel from normalized expectations.

| Series suffix | Extra log amplitude A |
|---|---|
| linear | t(P₀ + Q₀) |
| quadratic | t P₀ + t² Q₀ |
| left | h Σⱼ(Pⱼ + Qⱼ), j = 0…n−1 |
| leftquad | h Σⱼ(Pⱼ + t Qⱼ) |
| divided | h Σⱼ(Pⱼ + h Qⱼ) |
| trap | left + h[(Pₙ + Qₙ) − (P₀ + Q₀)]/2 |
| end | t(Pₙ + Qₙ) |

The **divided** arm sums actual squared increments. For bounded D this contribution vanishes as n grows at fixed t. The **left** arm accumulates a local rate and has a nonzero continuum limit in general. The comparison of **trap** with **linear** asks a different question. It measures whether to update that rate as the electrons move. A preference for linear over quadratic at the starting point alone cannot distinguish these interpretations.

For the [fits](path/frozen.json), the six coefficients multiply P₀, Q₀, hΣPⱼ, hΣQⱼ, Pₙ and Qₙ in that order. We fitted the first two alone or added two differences from the endpoint, using the six old compact runs only. The regularizer on the dimensionless changes was 0.02 or 0.001 for the light fit. The historical strength was 0.4139870677 at depth two. In the files, t4n4 denotes t = 0.4 and n = 4. The long sweep uses step size 0.2. Full means t(P₀ + Q₀) and reduced means t(⅔ P₀ + Q₀). These controls and the sweep are exploratory. The rounded coefficient was motivated by the old fits. No network weights were trained.

## Statistical and numerical checks

We ran four new seeds on alternating checkpoints 310052 and 685120, each with 24 independently initialized chains. Each chain took 1,600 warm-up iterations and retained every second iteration for 400 observations. The sampler targets the compact state in reference coordinates. Trial energies use correlated importance sampling and the integrated kinetic estimator. The probability weight includes the determinant of the coordinate map. The wavefunction does not include that determinant. The largest per-step derivative bound for the repeated field is below 0.386.

For each contrast we use the largest error from chain influences, a delete-one-chain jackknife and 20, 50, 100 or 200 observation blocks. We average runs within each checkpoint, then average checkpoints. At each stage the error is the larger of propagated errors and the standard error across component means. These are approximate one-standard-error diagnostics. The same samples enter multiple tests. We have no multiplicity adjustment or guarantee against common sampling bias. The ten-run comparison includes the original development data and should not be treated as ten prospective tests.

[Variance controls](score.py) use periodic vector fields V with zero-mean observable div V + 2 V·∇log|Ψcompact| under the compact density. They include radial and Fourier fields in charge and spin channels. We also multiply fields by L and L²−1, where L is the initial slope of the log importance weight plus a fixed centering constant, and include the product-rule derivative. We regress each energy influence on the resulting 180 columns on the six historical runs, using 0.01 diagonal damping. We subtract the unweighted compact-sample mean of the frozen prediction. The raw estimate remains primary. Both versions, half-run results, leave-one-chain-out ranges, overlap and rank/folded split diagnostics are in [report.json](path/report.json).

[Independent checks](check_trail.py) reconstruct the path in input coordinates from the older separate kernels. They use a finite difference for the log determinant derivative and the original Ewald calculation. Across 16 inputs, two depths and seven amplitudes, the maximum energy discrepancy was below 4.2 × 10⁻⁸ µHa/e and the log-weight error below 4 × 10⁻¹⁴. This checks the implementation of the integrated estimator and shares its underlying identity. The [adapter tests](adapter_trail.py) reuse the previous JAX suite for forward and inverse evaluation, gradient, periodicity, translation, axis interchange, like-spin exchange and a smooth-input kinetic test.

## Replay

Run in this directory with the sibling HEG2D-order study present. The lightweight replay needs Python, NumPy and SciPy. Matplotlib is optional.

```bash
sha256sum -c --quiet SHA256SUMS
python replay_trail.py
python plot_trail.py
```

For full regeneration use the disposable Linux overlay from [HEG2D-order](../HEG2D-order), including its six reconstructed physical sample files and compiled libraries. Copy this folder's contents in last. Use the same single-threaded BLAS and x64 JAX settings. The optional sampler replaces raw data and may differ across builds. The deposited series contain the log weights, energy observations and predicted variance controls. Raw files are retained for regeneration. Intermediate matrices are omitted.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=7
export JAX_ENABLE_X64=1 JAX_PLATFORMS=cpu
g++ -O3 -march=native -ffast-math -shared -fPIC trail.cpp -o path/trail.so
g++ -O3 -march=native -ffast-math -shared -fPIC score.cpp -o path/score.so
old="644931 644932 645051 645052 645181 645182"
new="646311 646312 646313 646314"
# python sample_path.py
python prep_path.py $new
python trail.py $old $new
python score.py $old $new
python prior.py
python design.py freeze
python extend.py
python reduce_path.py
python long_control.py
python check_trail.py
python adapter_trail.py
python replay_trail.py
```

The code follows the Apache-2.0 license of the original reference.
