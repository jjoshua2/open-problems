# A stronger cubic state and a test on four unseen square cells

[Standalone cubic evaluator](rs90/state.py) · [106 parameters](rs90/params.npz) · [2D and 3D reference implementation](state_wave.py) · [Replay](replay.sh) · [All measurements](data)

**The 14-electron cubic candidate at radius 90 reached −8,500.61 ± 0.32 µHa/e.** The frozen residual saved **41.18 ± 0.62 µHa/e** versus the updated [PR 65](https://github.com/quantum-many-body-leaderboard/open-problems/pull/65) on its own reference distribution. Direct sampling of the new candidate followed by reverse reweighting gave **40.07 ± 0.51**. The long direct run passed our rank, kinetic and equilibrium compression checks. The separate all-negative uniform stress criterion failed. These are independent CPU research estimates with conditional sampling errors. No official score is claimed.

## What changed in the cubic state

The [original revision](https://github.com/quantum-many-body-leaderboard/open-problems/commit/e975c0bdc18ac666ea4b91a9b5f4aedab40e4589) of PR 65 used the tanh field with the fixed Gaussian spectrum. The [updated revision](https://github.com/quantum-many-body-leaderboard/open-problems/commit/280c23b8d4f7bb44642910cb4786a5fc264a66a2) adopted the sixth-order field from the [preceding experiment](../return/README.md). Both checkpoints matched our corresponding arrays exactly, including the original 36 patunz coefficients. [verify65.py](verify65.py) verifies both hashes and arrays. The new result is **52.26 ± 0.71** below the original revision on the same draws. The 11.07 ± 0.22 gain of sixth order over the original is already included in that comparison.

Let $H$ denote the bounded sixth-order field, $S$ the bounded neutral spectrum and $C(z)=z[1+(z/1.5)^6]^{-1/6}$. The new log amplitude is

$$
\log|\psi|=\log|\phi_{\rm SJB}|+H+S+
C\left(b+\sum_{j=1}^{32}a_j F_j+\sum_{m=1}^{12}d_m P_m+\eta H+\xi S\right).
$$

The 32 local features use four widths, two pair channels, three distinct-neighbor vector contractions and three contractions of traceless rank-two tensors per width. The twelve $P_m$ are sums of $|\rho|^2-N$ on successive reciprocal shells through squared index 13, counting one of each opposite pair. Tensor contractions extend the successful large-2D calculation to 3D. All correction factors are positive and preserve the base nodes.

The fitted coefficients of the two old bounded fields are **−1.00501 and −1.06772**. In the nearly linear regime of the outer limiter, much of the previous amplitude cancels and the new fields replace it. Farther out, the residual stays bounded. This observation concerns the fitted representation. The coefficients alone do not establish a unique physical decomposition.

[Development](data/screen_14_90.json) used 16 of 32 chains for training and 16 for selection. We [froze the fit](https://github.com/jjoshua2/open-problems/commit/bdf8a65ac172c83643a8366e5b69ebe284dbae3d) before evaluating the residual on an independent 128 × 1,536 reference walk. The [paired comparison](data/confirm_14_90.json) uses the actual local energy of the sixth-order state and the exact Dirichlet correction from the gradient of the added field. All values below are savings in µHa/e.

Residual | Saving vs revised PR 65
--- | ---:
Twelve Fourier shells only | 7.92
Local features only | 28.71
Pairs, vectors and shells | 30.16
Pairs, vectors, tensors and shells | 30.72
Old amplitudes alone | 1.64
Full model with both old amplitudes tied at −1 | 40.95
Full model with both amplitudes free | 41.18

Freeing the old amplitudes gained 10.46 ± 0.20 over the same raw basis alone. Replacing both coefficients by −1 and recentering, without refitting the others, cost 0.228 ± 0.031. The primary weight ESS fraction was 0.373 and the maximum weight share of one chain was 0.0097. The [direct comparison with both PR versions](data/compare65.json) preserves covariance. Repeating the cancellation idea in 2D at 74/10 gave only 1.62 ± 2.06 over a refitted residual without the old amplitude, so its advantage there remains unresolved.

## Convergence and reliability

Two seeds per earlier cubic state reproduced the short-chain convergence problem with 128 all-electron Gaussian Metropolis chains. We tuned the common step for 2,000 warmup moves, then fixed it and saved every 14th position. We computed split rank-normalized and folded R-hat using the larger of the two, following [the verifier's statistics code](https://github.com/quantum-many-body-leaderboard/verifier/blob/c2c1d668ee3b74ff1e59b1379c51ae5e0b640daa/qrec_verify/stats.py). At 4,096 retained positions log-amplitude R-hat ranged from 1.164 to 1.260. At 65,536 it still ranged from 1.015 to 1.018. A low log-amplitude R-hat requires enough draws per chain.

State | Seed | Samples | Energy ± SE | Local energy R-hat | Log amplitude R-hat
--- | ---: | ---: | ---: | ---: | ---:
[Revised PR 65](data/random441000.json) | 441000 | 196,608 | −8,460.92 ± 0.53 | 1.00188 | 1.00522
[New residual](data/precision.json) | 471000 | 196,608 | −8,500.61 ± 0.32 | 1.00159 | 1.00725

The [first direct residual test](data/residual_direct.json) at 65,536 had log R-hat 1.01738. A fresh longer run gave the second row using analytic first and second derivatives. The independent gradient-squared kinetic estimate differed from the local estimate by 0.20 ± 2.16. On the same draws the [Dirichlet estimator](data/residual_long.json) gave −8,501.16 ± 0.64. Computing the full trace approximately halved the standard error here. This is a precision comparison for equal draws. It does not measure end-to-end verifier speed.

The [current verifier compression test](https://github.com/quantum-many-body-leaderboard/verifier/blob/c2c1d668ee3b74ff1e59b1379c51ae5e0b640daa/qrec_verify/continuum.py) concerns the distribution of log density ratios with Jacobians under equilibrium sampling. We implemented its four global maps, sixteen pair maps, thresholds and chain-count adjustment in [check.py](check.py). On the residual's long run, 4,096 positions gave maximum B of 4.40 against a cap of 31.31, with all frequency tests clear. The twelve [prior candidate panels](data) also passed on independently sampled configurations. This reproduces one diagnostic, not an official verifier run.

The previous [uniform screen](data/stress.json) remains a separate failed test. At contraction 0.85 the base, revised PR and new residual respectively produced 124, 125 and 126 positive scores in 2,048 uniform probes. Two positives were new relative to the base. None occurred for the new state in 4,096 samples from its long run. Concentration of probability in an unseen region cannot be ruled out by these tests alone.

## A shell prediction at new sizes

The [preregistered formula](https://github.com/jjoshua2/open-problems/commit/67096860062808da74ae852077b84edc32d97ddc) fixes the eight added shell coefficients to

$$
\delta p_m=-p_m\frac{\sqrt{N r_s m}}{144}.
$$

The denominator is a rounded empirical normalization motivated by six prior fitted slopes. The exponent on the shell radius is motivated by the earlier [wavelength fit](../return/SLOPE.md). The exponent on density remains uncertain. We interpolated the underlying Muse Fourier bases between bracketing sizes of matching polarization and used the original radial coefficients for that spin and radius. [cells.py](cells.py) defines these research instances exactly. They were new to the fit and need not be listed competition instances.

The primary arms still reoptimize local terms on 16 × 256 base configurations. The reference fits those same local terms with no shell change. We tested on 24 fresh chains × 512 per cell. The savings below use µHa/e and paired delete-chain errors.

N / rs | Predicted slope | Fitted slope | Fixed rule saving | Eight free saving | Share
--- | ---: | ---: | ---: | ---: | ---:
[49 / 10](data/size_49_10.json) | 0.154 | 0.157 | 3.30 ± 0.43 | 4.39 ± 0.52 | 75.13%
[81 / 10](data/size_81_10.json) | 0.198 | 0.219 | 19.42 ± 1.74 | 15.56 ± 2.25 | 124.77%
[98 / 10](data/size_98_10.json) | 0.217 | 0.304 | 23.84 ± 3.55 | 25.01 ± 4.73 | 95.33%
[98 / 20](data/size_98_20.json) | 0.307 | 0.261 | 10.75 ± 1.25 | 10.62 ± 1.24 | 101.26%

All four point estimates met both predictions. The 49-electron case barely cleared the share threshold. Finite-sample fitting allows a constrained arm to beat the free fit. The rule beat constant 0.2 by 0.98 ± 0.24 and 0.88 ± 0.39 at the two 98-electron targets. At 81 electrons it lost 0.063 ± 0.021. The fitted slope fell when density radius doubled at 98, opposite to the predicted rise. The test supports a low-cost initialization and constraint. It does not identify a universal density exponent.

In a separate energy-free transfer, let $K$ be the target average gradient Gram matrix, $P$ the local coordinates, $c$ a donor and $u$ that donor with its shell coefficients replaced. Apply

$$
u_P\leftarrow u_P-(K_{PP}+0.001\,\mathrm{diag}(K_{PP}))^{-1}[K(u-c)]_P.
$$

This minimizes the first-order kinetic disturbance subject to the prescribed shell change. It requires configurations and gradients, but no target energy labels. Compared with copying and recentering the donor it saved 5.91 ± 1.01 at 81/10 and 2.63 ± 0.58 at 98/20. At 49/10 the difference was 0.18 ± 0.23, and the projected donor lost 3.70 ± 0.74 to the full fit. Donor references and all fitted arrays are in the linked rows.

## Why the largest 2D energies remain provisional

The independent 24-chain runs from 331000 passed the equilibrium compression tests. Yet local kinetic energy minus the integrated gradient-squared estimate was **528 ± 62** at 113/10 and **311 ± 46** at 114/10. The latter estimator can fluctuate heavily near nodes. Its standard errors can understate the uncertainty. At 113/10 even a [damped integration-by-parts identity](stein.py) gave 121 ± 28 at damping scale $Nd$. If $g=\nabla\log|\psi|$, $q=g\cdot g$, $m=A/(A+q)$ and $H$ is the directional second derivative along the unit gradient, the added term in the damped discrepancy is $2K m(1-m)H$, with $K=10^6/(2Nr_s^2)$. This follows by integrating the divergence of $|\psi|^2 m g$.

We applied 20 additional symmetric Gaussian Metropolis moves of width 0.048 in spacing coordinates to every third retained frame. Group errors by original chain. If the earlier draws were stationary, this update would leave expectations invariant. The changes below deserve attention even when the local energy barely moves.

N | Change in kinetic discrepancy | Change in local energy | Change in mean squared log gradient
--- | ---: | ---: | ---:
[113](data/refresh_113_10.json) | −259.55 ± 83.81 | +5.21 ± 3.41 | +5.97 ± 1.83
[114](data/refresh_114_10.json) | −332.04 ± 124.26 | −2.66 ± 7.44 | +7.31 ± 2.72

The gradient tail appears sensitive to the sampler. These diagnostics neither establish a bias of the same size in the local energy nor clear the candidates for a record. They also limit how strongly to interpret larger-cell extrapolations. A useful next test is independent long sampling with both single-electron and all-electron moves, tracking the tail and kinetic identities throughout warmup. We did not alter the submission states.

## Reproduction and scope

Run from research/heg-periodic-fields in a disposable copy. The [short replay](replay.sh) restores hash-checked checkpoints, builds the CPU paths, and compares the packaged states to an independent implementation. Pass --full to regenerate the experiments. Full replay writes several GB in the sibling banks directory. The experiments used NumPy, SciPy, C++17 with OpenMP, and double precision. Different floating-point implementations may change Monte Carlo paths. The submitted JAX runtime and official two-seed verifier were unavailable here.

~~~sh
bash wave/replay.sh
bash wave/replay.sh --full
~~~

[rs90/state.py](rs90/state.py) is self-contained and accepts the adjacent [params.npz](rs90/params.npz). It shares the determinant, Fourier sums and local moments across the bounded layers. Its NumPy log magnitudes agreed with the independent C++ evaluator within $8\times10^{-14}$ on the export probes. The [trace check](precision.py) compares the analytic Laplacian to finite differences of independently evaluated first derivatives. The [2D implementation](state_wave.py) uses the parent modules and the per-cell JSON. Input coordinates are Cartesian bohr. JAX requires 64-bit mode. We tested the NumPy path only.

[Value-only timing](data/timing.json) measures individual 32-position batches on one thread. At 113 electrons the sampler needed about 547 µs per log value, while computing log value, gradient and full energy took about 8,955 µs. These operations have different outputs. The value-only path skips unneeded derivatives in Gaussian proposals and compression probes. The cubic candidate's analytic local estimator had a standard error of 0.319 versus 0.636 for the Dirichlet estimator on identical samples. That implies about four times the draws for the latter at equal precision if autocorrelation and variance scale as observed. This excludes estimator overhead and makes no claim about GPU speed.

All reported uncertainties are one standard error conditional on the stated chains and frozen models. Absolute energy errors use chain means. Reweighted differences use paired delete-chain errors. Shared streams across cells preclude treating the case counts as independent significance tests. The 3D all-electron random walks use a CPU RNG, separate from the verifier. The earlier 2D banks use mixed gradient and random-walk proposals with alternating uniform and compressed starts. For the residual direct tests, the energy field in residual_long and residual_direct is the Dirichlet estimate. [precision.json](data/precision.json) holds the full local estimate on the same long samples. The first report of the 3D transfer and the earlier [large-cell study](../return/README.md) remain separate for comparison.
