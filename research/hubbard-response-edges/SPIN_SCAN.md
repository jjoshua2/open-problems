# Try total-spin competitors before spending more Krylov steps

**Exploratory follow-up, 26 December 2026.** Trying nested free fillings at several total spins lowered the two-step energy on 136 of 273 finite Hubbard cases. It matched numerical references on 19. Eighteen belong to an analytically solvable family. The nineteenth is the [4×3 periodic spin transition](FERRO.md). These are finite controls, separate from the 6×16 and 6×32 entry measurements.

[Summary](spin_summary.csv) · [Per-case comparison](spin_scan.csv) · [All spins](spin_trials.csv) · [Full-shell comparison](spin_vs_shell.csv)

## A cheap intervention

With 2n particles, try S = 0, …, n up to the available orbitals. Fill the lowest n + S up orbitals and the lowest n − S down orbitals in **the same ordered free basis**. Use the same tie-breaking convention as the [initial test](../hubbard-shell-sectors/README.md). Every down orbital is already occupied by an up electron, so the total raising operator kills the determinant. Its spin projection is S, hence its total spin is S. The on-site doublon multiplier exp(−gD) and H commute with total spin. Lowering the resulting state S times gives a balanced representative with the same energy. Calculations in the smaller spin-imbalanced basis are enough to compare energies.

Optimize g for each spin, then use the lowest Rayleigh quotient in the span of that state and its first two powers of H. Choose by variational energy alone. The reference eigenvalues enter only the error analysis. Because S = 0 is included, adding more starts cannot increase the exact minimum. This scan was motivated by an observed failure and evaluated retrospectively. The separate [predictor experiment](GAP.md) used a frozen test.

| Sample | Lower energy vs original | Original mean error | Scan mean error | Mean error selecting spin before the two steps |
|---|---:|---:|---:|---:|
| New 108 | 71 | .057773 | .009549 | .010933 |
| Earlier 81 development | 26 | .021424 | .010595 | .010950 |
| Earlier 84 test | 39 | .027573 | .007238 | .007504 |
| All 273 | **136** | **.037696** | **.009148** | .009883 |

Units are t per site. The win threshold is 10⁻⁸ per site. The all-spin scan reduced mean error by 75.7% overall. It helped on 123/129 tied cases and 13/144 unique free fillings. On the new 108, the mean sum of sector dimensions divided by the original balanced dimension was 1.79. This is a count of vector entries. It does not measure wall time. Orbitals, sparsity and cost per iteration vary. The cheap option of selecting spin solely by the optimized parent energy can lose to the baseline on individual cells.

**How it stacks up against a stronger baseline.** On the 36 original tied test cases the median two-step errors were .050313 for the original start, .011459 for the best individual shell product, .003113 for the spin scan and .000936 for the full shell. The scan beat the full shell 12 times and lost 24 times. Taking the lower variational energy of the two gave .000931. The existing full-shell two-hop calculation beat the spin scan on all 36 with median .000355. Keep full shell plus hop paths when that space fits. The scan makes sense as a smaller competitor and as a way to include spin sectors beyond the initial free shell.

## Why 18 cases have a closed-form ground energy

This is an application of the known degenerate-orbital mechanism in [Mielke, 1999](https://doi.org/10.1088/0305-4470/32/48/304). The following argument specializes it to the boundary conditions used here.

Take a rectangular torus with both lengths at least three, **antiperiodic** boundaries along both axes, four electrons, nearest-neighbor hopping t = 1 and diagonal hopping $|t'|<1/2$. Both diagonal directions are present. For $a=\cos(\pi/L_x)$ and $b=\cos(\pi/L_y)$ the exact total ground energy for all $U\ge 0$ is

$$
E_0=4[-2(a+b)-4t'ab].
$$

The one-particle dispersion is $-2(c_x+c_y)-4t'c_xc_y$, with $c_i$ the cosine of an allowed momentum. It decreases strictly in each cosine under the stated restriction. The four choices of independent signs of $\pi/L_x,\pi/L_y$ therefore span the lowest eigenspace. The kinetic energy of four electrons is at least four times this minimum, and repulsion is nonnegative. Fill these four spatial orbitals once each with parallel spins. The energy attains the lower bound, double occupancy vanishes and two applications of total spin lowering reach the 2+2 population.

**Uniqueness in the balanced sector for U > 0.** Equality forces support in those four orbitals and zero double occupancy. Choose a basis of the four-dimensional spatial eigenspace by interpolation on the corners (0,0), (0,1), (1,0), (1,1). In either direction the cardinal functions at sites 0 and 1 are proportional to sin[π(1−x)/L] and sin(πx/L), scaled by sin(π/L). Products give the four orbitals. They need not be orthogonal. At each corner, annihilation restricts to differentiation in its one associated creation operator. Zero double occupancy there eliminates every coefficient containing both spins in that orbital. Four electrons thus occupy the four basis orbitals singly.

At (2,2) every interpolating orbital is nonzero. Annihilating both spins gives separate coefficients for each possible pair of vacant orbitals because the remaining products are linearly independent. For each pair the two coefficients with interchanged spins must agree, by fermionic antisymmetry. Thus the spin tensor is fully symmetric, giving S = 2 and a single vector at fixed spin projection. At U = 0 this uniqueness argument does not apply.

[All 18 checks](four_particle.csv) matched the total-energy formula to within 4.3 × 10⁻¹⁴. They include 3×3 at t′ = ±.2, 4×3 at ±.3, 4×4 and 5×3 at zero, each at U = 3, 7 and 13. The proof depends on the two antiperiodic boundaries and the filling. There is no corresponding conclusion for the large periodic 1/8-hole cells.

## Reproduction

Use [the forecast data](new_solutions.csv), the prior small-cell folder and the scientific Python environment from [the study](JOINT_REPLAY.md). From this directory run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 scan_spin.py ../hubbard-shell-sectors --old
python3 spin_report.py
~~~

[Run summary](spin-report.log). The first attempt to extend the scan in a clean directory lacked the new reference table and stopped. With that input present, all 108 new rows and their constituent spin trials matched the original scan byte for byte before the other 165 were added.
