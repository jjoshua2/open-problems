# Independent local-energy audits of capped polarized fluids

This is a pointwise test of the frozen polarized 128-electron state at $r_s=30$ and final twists 10 and 11. It checks the signed determinant, log magnitude, all 256 score components, exact coordinate trace, kinetic energy and neutral-cell potential. The source of parameters is [cap128](../day/data/cap128.json). The [initial 128 run](data/oracle.json) passed all eight points. Its maximum absolute score error was $1.37\times10^{-12}$ or less and the largest local energy difference was below $7\times10^{-9}$ µHa/e. The 128 test also passed after addition of the 64 mode. It cannot establish sampling equilibrium, phase identity or a variational energy difference.

## Replay

Run `bash grid/replay.sh build` followed by `bash grid/replay.sh checkfixtures` for the portable 128 audit. It uses eight [exact inputs](data/fixtures.json), including the two synthetic transitions. [fixtures.py](fixtures.py) extracts them from the larger Q-06 banks and verifies their float64 hashes against the saved audit. Explicit `--banks` still regenerates the selection from scratch.

Run in `research/heg-periodic-fields/` with NumPy, SciPy and CPU PyTorch. The native comparison also needs `work/p128.so` and `work/day/{density,gas128,gascap128}.so` from the matching checkout. With those libraries built and the earlier Q-06 banks available locally, run

```bash
export OMP_NUM_THREADS=1
source day/env.sh
nice -n 18 python3 grid/oracle.py \
  --banks /tmp/heg-release/research/heg-periodic-fields/work/day \
  --out grid/data/oracle.json
```

For a separate build in a clean checkout, `bash day/replay.sh build` supplies the base evaluator and density kernel. After sourcing `day/env.sh`, run `nice -n 18 python3 day/gasbuild.py` and `nice -n 18 python3 -c 'import gasbuild; gasbuild.build(128, capped=True)'`. The latter builds only the capped library without refitting parameters. The bank directory must contain `freshCap10.npz`, `freshCap11.npz`, `recover10.npz` and `recover11.npz` from [capfresh](../day/capfresh.sh) and [recover](../day/recover.sh). These require their parent banks for regeneration.

Use `--twists 10 --out /tmp/cap10.json` for one twist, or `--no-native --out /tmp/capIndependent.json` to run without any shared libraries from this repository. The latter still checks the fresh local energies, kinetic balances and all physical banked potentials. It cannot compare scores against the native evaluator or replay uncapped kinetic energies. The Python code uses one PyTorch thread, float64 coordinates and complex128 Fourier sums. Keep BLAS at one thread. The output records elapsed wall time, peak resident memory in KiB, raw values, errors and thresholds.

## 64-electron audit

After [initialization](initial.sh) and [the first measurements](start.sh) have produced their outputs, run

```bash
export OMP_NUM_THREADS=1
source day/env.sh
nice -n 18 python3 grid/oracle.py --check64 gridG64r30A10 gridG64r30A11
```

The two arguments are *measurement* names in twist order 10 and 11. Their `day/data/*.json` manifests supply the parameter file names through `fit`. Coordinate and energy banks default to `work/day`, overridable with `--banks`. This mode requires `work/p64.so`, `work/day/density.so` and `work/day/gascap64.so` for native comparisons and writes `grid/data/oracle64.json`. Passing `--no-native` still checks the original saved local energies and kinetic balances at the two measured points.

With an $8\times8$ triangular cell, the longest radial cutoff of 7.58 exceeds half the parallelogram height. The oracle selects the shortest of nine neighboring images for the radial pair sum. The density mesh has 64-cell knots, and the 64-electron trial uses 32 inversion pairs. Only the second gate changes its inner scale. For input $v$ and $u=v/\sqrt{1+v^2}$ use $B=\operatorname{asinh}(v)+u^3/6+7u^5/40$, then subtract $\log(1+\exp(4(B+3.75)))/4$. The first gate keeps its original scale.

Each twist uses the middle saved step on zero-based chain 3 (or the last available chain if fewer). To stress the cap separately, start from the closest gate value among a fixed sparse set of draws, move along the gate gradient toward $B=-3.75$ and bisect a crossing. If this search stalls, try a segment between draws or a two-cloud compression and report the method used. A missing crossing fails the check. Each point gets a full 128-coordinate AD trace and both Ewald splittings. The transition configuration is synthetic and contributes no Monte Carlo estimate.

## Independent construction at 128

[oracle.py](oracle.py) takes the mathematical state and saved coefficients as inputs. Its value and derivative code does not call the production kernels.

* Positions are measured in $r_s$ bohr. The triangular primitive area is $\pi$. The cell has integer rows $(12,-8)$ and $(-2,12)$ in the primitive basis. For the cell matrix $L$ and twist bits $b$, fill the 128 lowest squared norms of $k=2\pi(g+b/2)L^{-T}$ over the full integer grid. Check that all occupied waves have occupied inverses, then retain one cosine and sine pair for each $g_1\ge0$. Translating one row by $L_j$ multiplies its entries by $(-1)^{b_j}$.
* Each nearest-image displacement $d$ is used once as an unordered bond. For vector or tensor channel fields $e_{ij}$ at a center $i$, form the matrix of their inner products after summing over neighbors. Subtract twice the single-bond Gram matrix to remove self-contractions. Dipoles are odd at the opposite end, quadrupoles even. In two dimensions the traceless quadrupole of $u=d/3$ has orthonormal components $(u_x^2-u_y^2,2u_xu_y)/\sqrt{2}$. This realizes its Frobenius inner product with two components. All nonzero channels of this polarized fit are spin blind. The three mixed fields, polynomial backflow, compact radial pair terms and parallel-spin cusp are evaluated from raw coordinates.
* The second gate before capping has value $B=2[\operatorname{asinh}(v)+u^3/6+7u^5/40]$, with $v$ half of the second scalar input and $u=v/\sqrt{1+v^2}$. The capped term is $B-\frac12\log(1+\exp(2(B+7.5)))$. Automatic differentiation includes its curvature, largest in magnitude at $B=-7.5$.
* For the unrestricted density mesh, match saved knots by geometric distance. Sum both signs of every quadratic wave, weighted by $1/(2N|q|^{3/2})$. Sum all six Bragg legs with all ordered pairs of complementary legs and weight $1/(4N^2)$. The factors compensate the two sign choices and the two orderings. Equal complementary legs occur once per sign, automatically giving half the generic coefficient. The phases are evaluated by direct trigonometric sums.

For $\ell=\log|\Psi|$, differentiate the scalar value once with the graph retained, then differentiate each score component separately and sum its own coordinate derivative. This gives the full trace with no random probe or finite-difference step. The pointwise kinetic energy is

$$
T=-K(\Delta\ell+\|\nabla\ell\|^2),\qquad K=\frac{10^6}{2Nr_s^2}.
$$

The recorded balance is $T-K\|\nabla\ell\|^2$. It need not vanish pointwise. All energies and the scaled trace error are in µHa per electron. For the neutral 2D cell of area $A$, the potential uses direct $\operatorname{erfc}(\alpha r)/r$ image sums including nonzero self-images, the full signed reciprocal sum $\pi A^{-1}\sum_{q\ne0}|\rho_q|^2\operatorname{erfc}(|q|/(2\alpha))/|q|$ and subtraction $N\alpha/\sqrt{\pi}+N^2\sqrt{\pi}/(A\alpha)$. Here $\rho_q=\sum_i e^{iq\cdot x_i}$. Multiply the sum by $10^6/(Nr_s)$. Check both $\alpha\sqrt A=3.6$ and $4.35$ with direct images through ±3 and reciprocal indices through ±16.

## Which states are compared at 128

The script verifies shape, dtype, occupation, seed, twist, parameters and fit metadata against the saved manifests. It records the model digest and the coordinate digest for each selected point. Per twist it uses

1. Fresh capped chain 3, time index 896, chosen independently of the observed energy.
2. Minimum and maximum uncapped $B$ over all 16 recovery chains at stride 256. These stress the ordinary and anomalous populations.
3. A synthetic point at the cap midpoint, found by bisection along a periodic displacement between the two extrema. This tests curvature even if both sampled populations saturate the gate.

All four points compare the capped oracle against the capped native evaluator by default. The original recovery rows were measured with [last128](../day/data/last128.json), so their archived kinetic and energy columns are checked against the uncapped native parent separately. Only coordinates and potentials are common across those states. The fresh rows are compared directly with the independent oracle. The synthetic point has no saved energy. The checks save failures before returning a nonzero exit code for threshold violations. No energies from these selected examples are averaged.

## Final fluid fits at 30

After T, the direct Smooth stage and integrity, run `nice -n 4 bash grid/replay.sh checkrefits`. This uses the T banks of the D fit and the F banks of the Smooth fit. [The 128 checks](data/refitChecks.json) take chain 3 at the middle saved time on both twists of both models. They check model hashes against the integrity report. [The 64 checks](data/refit64.json) use the D fit and also include the two synthetic cap transitions. The original cap128 comparison retains its separate equality check against the uncapped parent. These are extra local checks on the archived samples. They give no extra statistical weight to the energy estimates.
