# Moving the nodes in balanced 2D and 3D electron gases

**Start with [state.py](state.py) and the matching weights below.** Use the complete NPZ as a dictionary of arrays, Cartesian bohr and float64. The JAX entry point is state.py:build. Each file replaces the entire previous state. It already contains the base, amplitude and new nodal coefficients. The response files include one further amplitude optimization after moving the nodes. The original SJB polynomial form and starting weights are credited to patunz. See [inputs](../inputs.json) and [pinned PR revisions](data/refs.json) for lineage.

## Recommended verifier order

These are CPU research estimates in µHa per electron. Positive savings mean the candidate was lower. The savings compare both states on common draws. They should not be computed by subtracting a short PR log from the direct mean. The table uses the matched amplitude estimator described below for the 2D rows. The original PRs can change after this snapshot.

PR | Cell | Checkpoint | Direct energy ± SE | Paired saving vs pinned PR
---|---|---|---:|---:
[65](https://github.com/quantum-many-body-leaderboard/open-problems/pull/65) | cubic 14/90 | [response-14_90.npz](response-14_90.npz) | −8519.39 ± 0.36 | [13.43 ± 0.33](data/response14_90.json)
[52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) | cubic 14/30 | [params-14_30.npz](params-14_30.npz) | −22974.94 ± 1.68 | [23.47 ± 1.66](data/stable14_30.json)
[50](https://github.com/quantum-many-body-leaderboard/open-problems/pull/50) | cubic 14/60 | [params-14_60.npz](params-14_60.npz) | −12378.65 ± 0.53 | [18.17 ± 0.66](data/stable14_60.json)
[42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42) | square 26/30 | [response-26_30.npz](response-26_30.npz) | −31943.39 ± 1.40 | [10.37 ± 1.21](data/responsePR42.json)
[41](https://github.com/quantum-many-body-leaderboard/open-problems/pull/41) | square 26/20 | [params-26_20.npz](params-26_20.npz) | −46348.42 ± 2.04 | [13.97 ± 1.54](data/pr41.json)
[45](https://github.com/quantum-many-body-leaderboard/open-problems/pull/45) | square 26/10 | [params-26_10.npz](params-26_10.npz) | −85487.66 ± 5.58 | [3.46 ± 3.84](data/pr45.json)

**Hold 45.** Its change remains unresolved. The first five are candidates for long verifier runs. All six pinned cubic hashes match the corresponding [93-parameter spin and charge checkpoints](../unified/README.md). PRs 41 and 42 had already moved to different AGP singlet kernels and reoptimized base parameters. PR 45 used the periodic and angular correction. We fetched and hash-checked the 2D arrays. The [comparison code](compare.py) reproduces their forms on CPU. The [independent NumPy checks](data/parity.json) agree in log magnitude within 3 × 10⁻¹³ on the probes. JAX and the official two-seed verifier were not run. No record claim.

## What changed in the wavefunction

Use coordinates in spacing units, cell length L and k = 2π/L. Write $y^0=x+B_p+B_a$ for the original backflow split into parallel and antiparallel contributions. For each coordinate of a displacement let $v=1-\cos(kx)$. Define

$$
t=\sum_d(v_d+v_d^2/6+2v_d^3/45)/k^2,\qquad
F_{wc,i}(x)=\sum_{j\in c, j\ne i}e^{-t(x_{ij})/w^2}\nabla t(x_{ij}).
$$

The new quasiparticle coordinates are

$$
y=y^0+\sum_c a_c B_c + \sum_{w,c} b_{wc}F_{wc}(x)+\sum_{w,c}d_{wc}F_{wc}(y^0).
$$

The first field uses widths 0.48, 0.68, 0.95 and 1.35. The second uses 0.68 and 0.95. This is affine in the 14 backflow coefficients. The original cascade evaluated the last field on the newly displaced coordinates. Its linearized optimization missed the feedback between the passes. At 14/90 the [cascade](data/fit14_90.json) lost about 6541 with weight ESS below 0.1%. Evaluating the second field at the fixed $y^0$ gave a [development saving](data/affine14_90.json) of 12.27 ± 0.57 with 70% ESS. The repair was chosen on the same screen and then tested independently.

Use the determinant of the up–down pair matrix

$$
M_{ij}=1+2\sum_{q\in\mathrm{occupied,+}}\cos(q\cdot(y_i-y_j))
 +2\sum_{s=1}^3\lambda_s\sum_{q\in s,+}\cos(q\cdot(y_i-y_j)).
$$

Here + selects one representative of each opposite pair. The three shells start just outside the occupied set. At zero added shell weights the matrix factors into two filled real-orbital matrices with a constant normalization. Subtracting $(N/2-1)\log 2$ in the log restores the original convention. Zeroing all 17 new parameters recovers the original determinant at its original coordinates. The full cubic state has 110 scalar entries and the square state has 94.

[Sign brackets](data/witness.json) give concrete evidence of nodal motion. Bisection between configurations of opposite original signs left endpoints less than 10⁻¹¹ apart. The new signs agree at these endpoints and the new magnitude is much larger than both old magnitudes. On 98,304 target positions the signs differed 267 times at 14/90 and 124 times at 26/30 before amplitude relaxation. This demonstrates changed zeros. A difference in energy includes accompanying changes in magnitude and cannot be equated to the exact fixed-node error. No nodal-cell topology or ground-state optimality is inferred.

## Fit and cross-dimensional tests

The [fit](learn.py) uses a regularized tangent energy solve. If $O_i$ is the centered wavefunction derivative divided by the old wavefunction, $g_i=\langle O_i(E_L-\bar E)\rangle$. Form the symmetrized matrix of $\langle O_i[(E_L-\bar E)O_j+\partial_j E_L]\rangle$ and solve for the negative gradient with a diagonal shift in scaled coordinates. We used one-sided differences with step 10⁻⁵, signed determinant ratios and analytic coordinate derivatives. This estimates a search direction. All reported tests evaluate the nonlinear candidate itself. The initial 3D fits used 24 × 768 configurations per density. Square fits used 16 × 1024 after fitting a 41-term amplitude on SJB draws. An equal number of other chains screened the fits.

**The architecture transferred. Copying the complete parameter vector across dimension failed.** At radius 30 the complete 2D vector lost 60.27 ± 12.73 in [3D](data/transfer14_30.json), with weak overlap. The reverse lost 4.80 ± 1.56 in [2D](data/transfer26_30.json). With unchanged backflow a single added shell at −0.03 saved 5.92 ± 0.61 and 2.52 ± 0.18 respectively. The value was informed by both fits. The 2D test reuses the screen.

After optimizing backflow, [dropping pairing and refitting the backflow](ablate.py) cost 1.23 ± 0.09 at [14/90](data/ablate14_90.json), 2.72 ± 0.79 at [26/30](data/ablate26_30.json) and 3.90 ± 0.74 at [26/20](data/ablate26_20.json). Keeping the full backflow but replacing all pairing weights with (−0.03, 0, 0) cost 0.14 ± 0.01, 1.31 ± 0.30 and 1.65 ± 0.43 respectively. At [14/60](data/ablate14_60.json) that simplification even saved 0.21 ± 0.04. A compact cubic alternative is worth testing. Keep the three-shell fit for square cells for now.

**Transfer without fitting new nodal parameters.** Linear interpolation in radius from the neighboring 30, 60 and 90 cubic fits kept each target's known amplitude and base. The archived reference draws had previously measured those baselines. Neither their local energies nor nodal coefficients entered these interpolations. Each screen used 128 × 384 reference draws. These three cases still need direct sampling of the candidates.

PR | Interpolated checkpoint | Saving vs target baseline | Nearest-donor saving | Weight ESS fraction
---|---|---:|---:|---:
[51](https://github.com/quantum-many-body-leaderboard/open-problems/pull/51) | [params-14_40.npz](params-14_40.npz) | [21.20 ± 0.76](data/transfer14_40.json) | 19.68 ± 0.65 | 0.875
[49](https://github.com/quantum-many-body-leaderboard/open-problems/pull/49) | [params-14_70.npz](params-14_70.npz) | [16.24 ± 0.44](data/transfer14_70.json) | 15.68 ± 0.40 | 0.716
[44](https://github.com/quantum-many-body-leaderboard/open-problems/pull/44) | [params-14_80.npz](params-14_80.npz) | [13.70 ± 0.52](data/transfer14_80.json) | 13.59 ± 0.59 | 0.343

The 80 screen had a maximum unnormalized weight near 263. Its error estimate is especially sensitive to rare samples. Interpolation beat the nearest donor by point estimate on these three tests. This is not evidence of a universal exponent.

## Precision and independent tests

We [froze the six nodal fits](https://github.com/jjoshua2/open-problems/commit/1e8ad8d288552cd32c5a956aa874e358f69a744f) before direct sampling. Each primary walk used 64 uniform starts, 2,000 warmup proposals and 1,536 retained samples per chain at stride 14. Relative to the same positive factor and the old determinant, the first three cubic gains at 30, 60 and 90 were 23.47 ± 1.66, 18.17 ± 0.66 and [11.84 ± 0.41](data/stable14_90.json). The analogous square gains at 10, 20 and 30 were [25.24 ± 2.53](data/stable26_10.json), [16.52 ± 1.32](data/stable26_20.json) and [17.07 ± 0.78](data/stable26_30.json). The 26/30 log-amplitude R-hat was 1.0112. A [second run](data/extra26_30.json) of 48 × 3,072 gave 1.0053, a gain of 15.85 ± 0.70 and direct energy −31943.85 ± 1.07.

One [amplitude update](relax.py) applied the earlier gradient projection to derivatives of the bounded field at the changed nodes. Fit on 24 primary chains and screen on the remaining 40. We [froze two updates](https://github.com/jjoshua2/open-problems/commit/b431adce908ef82b0405382370e597c4b9f4393f) before fresh 48 × 2,048 walks. Compared with their respective [14/90](params-14_90.npz) and [26/30](params-26_30.npz) nodal-only updates, these saved another 1.42 ± 0.10 and [1.31 ± 0.28](data/response26_30.json). The [14/30 screen](data/relax14_30.json) is exploratory. Its response weights have no independent test.

The paired energy of a different determinant uses that determinant's own derivatives. To compare two amplitudes, first use the desired determinant at a common amplitude, then add the positive gradient cost of the log-amplitude difference under the desired density. This order matters across nodes. For the pinned square comparisons we used every second target position. The matched estimator uses the candidate's positive amplitude as the common factor. An alternative using the PR's own base amplitude gave savings of 11.49 ± 1.91, 12.66 ± 2.26 and 3.93 ± 7.54 at 30, 20 and 10. The unrelaxed 26/30 model saved [9.23 ± 0.99](data/pr42.json) under the matched estimator. Earlier angular archive comparisons are historical only.

**Near-node correction.** [stable.py](stable.py) computes positive amplitude and determinant derivatives independently. Use the stable and response files for energies. The check files preserve a rejected subtraction diagnostic and valid sampler and compression data. On row 26903 of 26/30, the old log determinant Laplacian was about −1.85 × 10¹⁴. Subtraction between different numerical representations of the old node made the initial local estimate spuriously positive at 19,140,520. The isolated calculation gave −31,134.066 and [three finite differences of the standalone state](data/near.json) agreed within 0.002. We rescored all six walks without dropping any rows. The repaired sample standard deviation at 26/30 was 175 µHa/e instead of 61,149. Reweighting near nodes can still have heavy tails. Estimates and delete-chain standard errors are conditional diagnostics. Sign counts and finite checks cannot establish exact nodal topology.

All six primary and both response walks passed the equilibrium compression panels. The stricter all-negative stress on 2,048 uniformly random points compressed by 0.85 failed for every model, including the original determinants. The largest primary kinetic discrepancy was 1.67 standard errors. All six primary local-energy split rank and folded R-hats were below 1.01. The first 26/30 log check above was the exception among primary log-amplitude checks. Both response log R-hats were below 1.007. None of these CPU checks substitutes for the actual verifier.

## Efficiency and reproduction

[Single-thread native timings](data/timing.json) measure median microseconds per proposal log value over 15 randomized repeats. Sharing radial and vector work with the amplitude, then reusing per-electron phases for the second pass, cut 14/90 from 53.0 to 23.4 and 26/30 from 105.3 to 42.4. Original fixed-node evaluations took 15.5 and 27.5. The fused path in [assemble.py](assemble.py) was checked across all eleven checkpoints after the walks. The slower separate implementation produced the reported samples. Use Model(g, v, fused=True) for future CPU proposals. These times exclude gradients, local energies and JAX compilation.

Run from research/heg-periodic-fields in a disposable checkout. Python, SciPy, NumPy, C++17 and OpenMP are required. Quick replay restores pinned inputs, builds native paths and checks the eleven exports. Full replay also recreates sample banks and refits, overwriting the copy's results. Allow several GB for the sibling banks directory and expect Monte Carlo paths to depend on floating-point implementation.

~~~sh
bash nodes/replay.sh
bash nodes/replay.sh --full
~~~

[Standalone wavefunction](state.py) · [Derivatives](node.cpp) · [Test plan](LOCK.md) · [Sampling checks](data) · [Response plan](RESPONSE.md)
