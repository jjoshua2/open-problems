# Normalized cubic corrections to a two-step Lanczos state

[Reservation before the measurements](https://github.com/jjoshua2/open-problems/blob/f61be98d536ed7eb2cd5256b6671a10598287ce3/claims/X-krylov-normalized-cubics.md) · [Standalone local evaluator](local.cjs) · [Solver and tests](bench.cjs) · [Raw numbers and fitted examples](results.json) · [Per-site comparison](comparison.csv)

**Keep the cubic correction for trials where a third Hamiltonian step is costly.** The 14-column version lowered energy relative to a refitted two-step polynomial plus a switched local-energy correction in 14 of 14 small comparisons. It closed a median **34.94% of the remaining error** on the six prespecified transfer cases. All 48 conditional finite-draw fits won on full evaluation. These are numerical research controls. No production state, record or speedup has been established.

The table gives remaining energy error times one million per site in each model's own units. Smaller is better. A displayed zero is agreement at the precision shown.

| Transfer case | K2 + switch | Cubic | Diagonal | Diagonal + switch bank | Diagonal + cubic | K3 |
|---|---:|---:|---:|---:|---:|---:|
| Square J2 = 0.50 | 184.65 | 129.91 | 162.19 | 149.77 | 113.05 | 53.55 |
| Square J2 = 0.65 | 3095.97 | 2710.44 | 2719.61 | 2518.99 | 2381.73 | 934.65 |
| Kagome 12 | 1.99 | 0.00 | 0.36 | 0.00 | 0.00 | 0.16 |
| Open Hubbard 2×5 | 4033.60 | 2410.28 | 2385.27 | 2378.15 | 2378.05 | 2525.18 |
| Periodic Hubbard 2×6, U = 6 donor | 97.61 | 55.38 | 50.95 | 46.44 | 49.98 | 40.75 |
| Open Ising 4×4 | 196.46 | 157.26 | 75.42 | 66.66 | 59.03 | 51.11 |

**The advantage depends on the comparison.** On the six transfer cases the cubic beat the 14-column switch bank six times, the 14-column diagonal basis three times, and three-step Lanczos twice. Four-step Lanczos had no losses at the stated tolerance. Variance increased relative to the main switch control on J2 = 0.65 and Ising. The tiny kagome example has only ten retained cubic directions and reaches the numerical reference. Its success may reflect a small symmetry sector.

**Exploratory combined version.** Adding the cubics to the diagonal control beat adding the switch bank in four transfer cases, tied on kagome and lost on the near-parent periodic Hubbard ladder. The open Hubbard win was only 0.10 millionths per site and split 4–4 under sampling. Across the six cases the combined method won 28 conditional fits, lost 12 and tied 8. Both frustrated squares and the Ising cell won all eight fits each. Across the whole panel, nine combined wins, four losses and one tie include three losses in the original four calibration cases.

**Where the method looks useful.** The simple Marshall-Jastrow trial on the J2 = 0.5 square closed 52.6% of the switched control's residual error. In the expanded comparison, adding cubics instead of extra switches closed 60.1% of the latter's remaining gap. With the much stronger J2 = 0.4 donor on that target, the expanded improvement fell to 24.5%. In the 2×4 determinant stress test, the primary gain closed only 4.25%. Recovering missing support does not repair every bad parent.

**Next test.** On a separately reserved, trained frustrated square, cache the two-step inputs and compare K2, diagonal, diagonal plus switch bank, diagonal plus cubic and K3 at matched wall time. Fit on a pilot, freeze the weights and test on disjoint chains with a positive guide covering the competing states. Check variance, tails, rank and total spin. Only take a gain that survives those checks into the current research verifier pair.

## How it works

A two-step Lanczos state takes the same linear combination of three numbers at every configuration. The three numbers are the amplitudes of the starting state and two orthogonal corrections. We let that mix depend on the **relative size and sign** of those amplitudes at the configuration being evaluated.

For a real normalized parent $q_0$, form the usual orthonormal Lanczos vectors $q_1,q_2$ using positive off-diagonal coefficients. At configuration $x$ use $z=(q_0(x), q_1(x)/4, q_2(x)/4)$. Keep all three linear columns and append

$$
C_{ijk}(z) = \frac{z_i z_j z_k}{\sum_m z_m^2}, \qquad i\le j\le k,\quad j\ge 1 .
$$

Use zero for a zero vector. These seven columns complete the ten symmetric cubic coordinates modulo the linear terms, since $\sum_i C_{iik}=z_k$ when the indices are interpreted symmetrically. The evaluator rescales by the largest absolute coordinate before forming any product. Each cubic obeys $|C_{ijk}|\le \|z\|_2$ and $C(\lambda z)=\lambda C(z)$ for any real scalar. It can have a nonzero value at a node of the parent. A parent ratio is never required. The final state can still have nodes and the usual local energy can still have heavy tails.

There is a second use of the same idea. Form the two extra cubic columns $f,g$ from just the first two coordinates. Append $f,g,Hf,Hg$. They transport nonlinear corrections from neighboring configurations. The primary model has at most **14 columns**. Minimize the Rayleigh quotient in their span after two-pass orthogonalization. Drop a column if its orthogonal residual is at most $10^{-9}$ of its original norm. Keep the ordinary polynomial columns first. The exact subspace minimum cannot be worse than the two-step minimum. There is no such guarantee against the switched or diagonal controls, after sampling, or against deeper Lanczos.

A single output amplitude needs at most the parent amplitudes reachable by **two** Hamiltonian moves. To get $q_2(x)$ one already needs $q_1$ at every neighbor. The same loop supplies $Hf$ and $Hg$. This counts query depth. More intermediate arithmetic and a larger fit remain, and evaluating a local energy generally extends the depth by one. On a stored full vector, ordinary Lanczos can be cheaper. No timing win is claimed.

For real signed permutations commuting with $H$, a one-dimensional symmetry of the parent is inherited, since the map is odd. Fixed occupancy and $S_z$ sectors are enforced by enumeration. The nonlinear map in a configuration basis does **not** in general preserve total spin, an arbitrary unitary symmetry, or size consistency. Do not use it to claim a singlet without a separate check.

## What we borrowed

- [E-219](../../log/2026-12-23-X-lattice-energy-factor-Claude.md) improved lattice states with a local-energy switch. [E-321](../../log/2026-12-24-X-exp-fermion-scaling-Devin.md), [E-344](../../log/2026-12-24-X-spin-factor-ed-Devin.md) and [E-345](../../log/2026-12-24-X-spin-factor-ed-goodref-Devin.md) found large differences across sign structures and starting states. The cubic can move amplitude onto an initially empty configuration without exponentiating an unbounded energy ratio.
- [The split operator work](../../library/ideas/correction-channels-one-object.md) motivates using more than powers of the full Hamiltonian. [The larger spin trials](../../research/retained-direction-large/README.md) motivate fitting the global polynomial on each new system and reporting variance separately. [F-242](../../log/2026-12-28-X-j1j2-square100-lowj2-approved-MUSE.md) shows why two steps from a poor parent can still lose.
- Related public work includes [Sorella's generalized Lanczos method](https://arxiv.org/abs/cond-mat/0009149), [few-step projected fermion states](https://arxiv.org/abs/1412.2656), [neural Lanczos recursion](https://arxiv.org/abs/2206.14307) and [nonlinear backflow iterations](https://arxiv.org/abs/1711.01993). The candidate contribution is the particular norm-divided symmetric cubic construction together with propagation of the first two nonlinear columns. I found no exact match in the index or a targeted search. Priority is unestablished.

## Test design

All reported energies come from full real double-precision sums over 784 to 65,536 configurations. Two Lanczos solves with different pseudorandom starting vectors estimate the reference energy in each enumerated sector. Both use the same Hamiltonian code. The largest target-energy discrepancy was $1.51\times10^{-12}$ in total energy. The largest donor or target residual norm was $1.87\times10^{-10}$. These are numerical controls, not rigorous ground-state certificates. The 2×4 periodic ladder has start-sensitive overlaps at the same energy. An overlap with one vector in a degenerate space cannot be interpreted as total ground-space weight.

The primary threshold was a median reduction of at least 10% in the remaining reference gap and at least four of six wins larger than $10^{-8}$ per site. Reduction is $(E_{\rm switch}-E_{\rm cubic})/(E_{\rm switch}-E_{\rm ref})$. Near-zero signed differences on kagome are roundoff. The rule and coefficient scale were frozen. Each system gets new linear coefficients. The transfer cases test a recipe, not reuse of the coefficients. The reference target vector enters only diagnostics.

- Calibration uses open 4×4 square and triangular Heisenberg with XXZ anisotropy 2 as donor, then periodic 2×4 and 2×6 Hubbard ladders with $U=2$ as donor and $U=8$ as target. The earlier experiments guided these choices. The Hamiltonians and parents here were regenerated. We did not import an old energy or checkpoint.
- Transfer uses periodic 4×4 J1–J2 from 0.4 to 0.5 and 0.55 to 0.65, a periodic 2×2 array of kagome cells from XXZ 1.5 to 1, open 2×5 Hubbard with 4+4 from 4 to 8, periodic 2×6 Hubbard with 3+3 from 6 to 8 and open 4×4 Ising from field 2.5 to 3.
- Stress tests use a Marshall-sign nearest-neighbor Jastrow on the open square and periodic J2=0.5 square, then simple real plane-wave determinants with a 0.4 onsite Gutzwiller factor on both quarter-filled periodic ladders. The four parent formulas are in the simple function. There are related targets across the panel. Treat the counts as descriptive.
- Spin exchange is in spin-½ units with $J_1=1$, in the $S_z=0$ basis. Ising uses $-ZZ-hX$ in Pauli units. Hubbard uses $t=1$ with periodicity along the legs only when indicated, one rung per column and a separate ordered bit block per spin. Never compare raw energies between different models.

## Comparators and checks

1. K2, K3, K4, K9 and K13 denote optimized polynomials of those degrees. The switched control adds one E-219 direction to K2 and refits all four together. Its switch uses 1.5 times the parent-weighted median squared off-diagonal contribution sum. We scan 17 positive times from 1/64 to 4 geometrically and refine both sides of the best log-grid point through nine halvings. This is a finite search. Several optima approach the search edge. The separate bank adds ten more switch times to that span. The raw switch is evaluated in numerator form with a continuous extension at parent zeros.
2. The split control uses all words of length at most two in the hopping and diagonal parts. The endpoint-only and transported-only cubic ablations share K2. The joint column in the JSON combines the primary model with the short split control.
3. The exploratory 14-column diagonal control multiplies K2 by the first three powers of the centered diagonal rescaled to $[-1,1]$ and adds $H D q_0,H D^2 q_0$. A further comparison adds either the 11 extra cubic columns or the 11 switched columns to this control. Each has at most 25 columns. Effective ranks vary and are recorded. These stronger comparisons were added after seeing the first results.
4. For each transfer cell, fit the last linear coefficients on 4,096 independent draws in each of eight seeds. Use a common proposal with half the probability on the K2 optimum squared and one quarter on each arm's normalized orthonormal row norms squared. Put the K2 optimum first and use its Hamiltonian image for its cross terms. Score frozen fits by full summation, never by their training estimates. The pilot basis, switch tuning, anchor and proposal still use full sums. These are conditional tests of coefficient noise. They give no mixing or wall-time evidence for a large-cell run. The later paired fits use separate seeds. In both draw arrays, the cubic and sw fields denote the two arms, with the common diagonal columns included in extraDraws.
5. Tests include a single spin bond, a noninteracting ladder, Hermiticity, extreme input scales and signed rescaling. A separate two-hop evaluator reproduces 3,901 selected amplitudes across nine model examples within $5.9\times10^{-14}$. On the 2×4 determinant trial it assigns nonzero amplitudes above $10^{-10}$ to 326 of 384 exact parent zeros. This alone says nothing about the correctness of the new signs.

## Reproduce

Run from this folder with Node 18 or later. No npm dependencies are required.

```sh
node bench.cjs tests
node bench.cjs case kag12
node bench.cjs all > replay.json
node check.cjs replay.json
```

The original runs used the same JavaScript routines in V8 with the panel split into batches. Shell provisioning failed. We checked the saved module interfaces in V8. The Node CLI and the Python index checker were unavailable here. Compare energies with tolerances, as nearly dependent columns and degenerate reference vectors can differ across engines. The JSON includes total energies, total variances, numerical ranks, seeds, both restart diagnostics, fits and local replay examples. The CSV reports per-site energies. In the JSON, changed measures the candidate weight on sign changes relative to the globally aligned parent, and support measures candidate weight on exact parent zeros. Neither compares signs with the ground state.

To evaluate an exported state, pass scalar configuration keys, a real amplitude callback, a function visiting all entries of a Hamiltonian row including its diagonal, and the matching fitted model. All calls within a row must share an amplitude scale. A global scale cancels from the final energy. Use the same initial state, geometry, gauge and basis as the fit. Here is a complete small example using the determinant stress case.

```js
const {build, panel, simple} = require('./bench.cjs');
const {evaluate} = require('./local.cjs');
const spec = panel.find(s => s[0] === 'lad4Trial');
const H = build(spec, spec[3]);
const q = simple(H, spec);
const {model} = require('./results.json').checks.find(
  s => s.id === spec[0] && s.model.weights.length === 14
);
function visit(i, emit) {
  emit(i, H.diag[i]);
  for (let k=H.ptr[i]; k<H.ptr[i+1]; k++) emit(H.col[k], H.val[k]);
}
const amplitude = i => evaluate(i, j => q[j], visit, model);
console.log(amplitude(0));
```

Use `compileModel(H, krylov(H, parent, 2), false)` for a new full-vector fit and set the last argument to `true` for the combined version if the diagonal has nonzero range. When a Lanczos coefficient vanishes, reduce the polynomial order. The standalone evaluator needs only the fitted constants and the callbacks. Large-system estimation of the constants and a production sampler are outside this benchmark.
