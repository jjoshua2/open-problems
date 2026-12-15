# Joint fit of spin amplitudes and electron coordinates

**The eight-shell correction lowered the estimated energy by 0.734 ± 0.174 µHa per electron beyond the [two-shell state](../spin-results).** The two-shell state already included the earlier spin refit. In a retrospective paired comparison on the same samples the full difference from the [frozen bounded-SR models](../grouped-results) was −1.545 ± 0.272 µHa/e. These comparisons are specific to the 26-electron square cell at r_s = 50.

[Published research update on QMBL issue #12](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/12#issuecomment-7740848246) · [Archived comment](issue-12-update.md)

## Independent measurements

The sampling reference for this experiment is the [spin-refitted model](../mode-results) before any coordinate change. We froze three candidates at [231d29d](https://github.com/jjoshua2/open-problems/commit/231d29d032c733ae1fe71a9e76128534eacc76eb) and drew [four fresh seeds](https://github.com/jjoshua2/open-problems/actions/runs/49565651594). The scalar control keeps the previous map, changing only the longest-wavelength spin amplitude by the same amount as the joint model. The joint fit can adjust all eight amplitudes and all eight displacements. The eight amplitude changes use existing entries in the model. The eight coordinate coefficients are additional parameters.

| Change in µHa/e | 310052 | 685120 | Equal mean |
|---|---:|---:|---:|
| Previous two-shell map versus spin refit | −0.449 ± 0.089 | −0.307 ± 0.087 | −0.378 ± 0.071 |
| Scalar control versus previous | −0.223 ± 0.214 | −0.668 ± 0.206 | −0.445 ± 0.222 |
| Joint versus scalar control | −0.343 ± 0.082 | −0.235 ± 0.081 | −0.289 ± 0.058 |
| Joint versus previous | −0.565 ± 0.256 | −0.903 ± 0.236 | −0.734 ± 0.174 |
| Joint versus spin refit | −1.014 ± 0.281 | −1.209 ± 0.252 | −1.112 ± 0.188 |
| Joint versus original frozen state, retrospective | −1.544 ± 0.428 | −1.546 ± 0.336 | −1.545 ± 0.272 |

Each row uses a direct paired contrast. The retrospective comparison reweights the same configurations back to the original box checkpoint by undoing the archived spin-density change. It does not add differences from separate experiments. The two box checkpoints differ from the model in [leaderboard PR #15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15). No value in this table estimates a gain over that submission.

The joint change versus the previous state was favorable for all four seeds (−0.637, −0.494, −1.005, −0.801 µHa/e), in both halves of each series, and with any one chain removed. Integrating the amplitude kinetic term by parts instead gave −0.816 ± 0.175 on the same samples. This serves as a consistency check. Both estimators share the same simulations.

## Why fit the two terms together?

Long-range plane-wave backflow has precedent in finite-cell electron-gas calculations, including [Azadi, Drummond and Vinko, Phys. Rev. B 110, 245145 (2024)](https://doi.org/10.1103/PhysRevB.110.245145). Their physical regime and energy estimates differ from this benchmark. Here the earlier two-shell test found a negative interaction energy between a spin-amplitude correction and a spin-dependent coordinate deformation. We therefore allowed the two changes to share one curvature calculation. The scalar control accounts for much of the average gain. The residual advantage of the joint fit shows the longest spin amplitude alone does not explain it. The experiment cannot distinguish the effect of changing the nodes from other amplitude changes.

## Derivation and safeguards

Let F contain the eight spin powers summed over each reciprocal shell, with unit self term subtracted and squared indices 1, 2, 4, 5, 8, 9, 10 and 13. For shell m, c_m is the number of representatives modulo inversion. Define U_m = −∇F_m/(2 c_m 2π√m), the signed longitudinal field used in [the previous experiment](../spin-results). For an amplitude vector d and displacement vector t,

    X(y) = y + U(y)t
    φ(X(y)) = exp(F(y)d) ψ_spin(y)

Write A = ∂X/∂y, g = ∇ log|ψ_spin|, b = ∇(Fd), h = g+b and D = 2NL². The sampling log weight is 2Fd + log det A. The integrated correction to the reference local energy is

    V(X) − V(y) + (|b|² + |A⁻ᵀh|² − |h|² − g·∇ log det A)/D

The primary evaluation instead uses the exact local amplitude correction, replacing |b|² by −Δ(Fd)−2g·b−|b|² and g in the last term by h. The geometric part still uses integration by parts.

[spin_response.py](../spin_response.py) differentiates the integrated expression twice at zero, including the Ewald potential, log determinant, and normalization of the weights. The fit pools twelve earlier sample batches equally, with each batch centered separately. With energy measured in µHa/e it solves

    (H + 0.1 diag(H) + 10 Cov[∇ log weight]) θ = −∇E

Here θ concatenates d and t. The covariance penalty discourages large weight changes. [fit.json](fit.json) records the matrix, direction and coefficients. The displacement Jacobian norm bound is 0.217 and the predicted standard deviation of the log-weight change is 0.286. The bound follows from summing 2π√m |t_m|. Each normalized signed pair Laplacian has norm at most one. The periodic inverse thus contracts and is evaluated by 24 fixed-point iterations.

[Finite differences](../response_test.py) checked the first two derivatives on random joint directions. [JAX checks](https://github.com/jjoshua2/open-problems/actions/runs/49566682271) compared a forward pairwise map and the packaged inverse on 12 configurations covering all four files, including signs, exchange, periodicity and the kinetic chain rule. The largest absolute log-amplitude discrepancy was 9.24e−13 and kinetic discrepancy 2.50e−16 Ha/e. See [parity.json](parity.json).

## Sampling limits

Four seeds × 24 chains × 400 retained positions gave 38,400 configurations. Warm-up used 16,000 proposals per chain. Sampling used stride 26 and opposite-spin swaps every eight proposals. Seeds 975431 and 975432 used checkpoint 310052. Seeds 975435 and 975436 used 685120. The SEM takes the largest of a chain jackknife, the chain influence estimate and block estimates for 20, 50, 100 and 200 observations. First across seeds and then across models, it uses the larger of propagated SEM and observed SEM between repeats.

The normalized weight overlap was at least 0.905. The ten heaviest observations accounted for less than 0.3% of each seed's weight. Removing those ten still favored the joint model in each seed. This is a sensitivity test only. All observations enter the primary results. Rank-normalized split R-hat reached 1.006 for energy and 1.0214 for the lowest spin power. Slow spin equilibration and the small number of independent starting models limit confidence. The next check should sample the new state directly and monitor spin as well as energy.

## Checkpoints and reproduction

Use [state.py](state.py) with [joint_310052.npz](joint_310052.npz) or [joint_685120.npz](joint_685120.npz). The two scalar controls use the same adapter. [Checksums](checkpoints.json) and [sampling diagnostics](provenance.json) give their provenance. These are research states. The separate verifier run for the previous two-shell model cannot qualify these files.

From the parent neural directory, replay the archived [primary](summary.json) and [retrospective](bridge.json) results using NumPy and SciPy.

```sh
python response-results/replay.py
python response_bridge.py
```

For a fresh reproduction use the [pinned dependencies](../../requirements.txt) in a disposable checkout. Restore the original samples as described in [the pilot](../spin-results) and run the following commands. The pilot hashes correspond to the archived trajectories. A different numerical environment can produce different samples.

```sh
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=4 JAX_ENABLE_X64=1 JAX_PLATFORMS=cpu
python response_test.py
for s in 771201 771202 771203 771204 771205 771206 771207 771208 771211 771212 771215 771216
do
  python spin_response.py "$s"
done
python fit_response.py
python pack_response.py
python check_response.py
for s in 975431 975432 975435 975436
do
  python sample_response.py "$s"
  mv "samples_$s.npz" mode-results/
  python evaluate_response.py "$s"
done
python response_diagnostics.py
python response_bridge.py --regenerate
python response_diagnostics.py
python response-results/replay.py
python response_bridge.py
```
