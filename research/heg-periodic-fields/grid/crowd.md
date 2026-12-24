# Static stress tests for the triangular gas and crystal

Use **crowd.probe(s)** on a day.gas.Gas or day.plane.Plane with the actual runtime coefficients, cap library and twist. Inputs are float64 Cartesian coordinates in units of \(r_s\) bohr. The screen evaluates the pinned amplitude used for chain proposals. It makes no energy estimate. From the research root, after the grid build, one example is

~~~bash
source grid/env.sh
research_cpu - <<'PY'
import json
from crowd import probe
from gas import Gas
for t in (0, 1):
    s = Gas(128, t, "gasP", "cap128", 30)
    print(json.dumps(probe(s), allow_nan=False))
PY
~~~

For a less artificial reference, supply **probe(s, reference=X)** with the same state's ordinary pinned bank. Up to 64 evenly spaced snapshots of the flattened bank enter the comparison. The returned IDs refer to **x, labels = crowd.starts(s)** except for bank rows, where **rep** is the index into the flattened bank. In a fresh research checkout build the uncapped scalar evaluator for each size and the matching scalarcap evaluator for every trial whose suffix is cap. The default is uncapped.

## Where a hidden concentration could survive

In Q-15, an unconstrained positive three-electron term rewarded large neighbor sums so strongly that ordinary chains missed a much denser population. See the research-index Q-15 crowding log for the 3D examples and the library entries on capped-displacement-square and crystal-density-mesh. Here the two residual gates in response/build.py and the mixed field in competition/tri_fields.h compress large arguments with asinh. The extra ceiling in day/ceiling.py limits only the second residual gate. Both day/gas.py and day/plane.py then add the Fourier pair and triangle fields directly. A positive cubic coefficient can reward coherent clustering. Pair penalties, determinant suppression, and destructive phases can reverse that tendency. Inspect the total amplitude.

The uncapped scalar evaluator allows subtraction of individual terms even at a determinant zero. **radial** includes the cusp. **first**, **mixed** and **second** are the three actual scalar gates including their offsets. **secondRaw** is the original uncapped second gate at the same parameters, after its own asinh transform. It is a separate diagnostic. At 64 the capped variant can also rescale the argument and output. We subtract the uncapped zero-block baseline so any finite capped value at zero survives. **pair** and **cubic** come from disjoint Fourier weight vectors. **elastic** covers the optional crystal sideband field. The scalar backend uses the spin-independent radial terms of these trials. An extension with distinct measured-spin radial weights must implement the same convention there before using this screen.

## Bounds

Let \(z_q=N^{-1}\sum_i e^{i q\cdot x_i}\), \(t_q=|z_q|\le1\) and \(U\) be the fitted Fourier contribution to the log amplitude. Combine interpolation weights for identical terms, absorbing \(N^2\) or \(N^3\) into the respective stored coefficients. The resulting coefficients \(a,b\) satisfy

\[
U=\sum_{q>0}a_q t_q^2+
\sum_{(i,j,k)} b_{ijk}\operatorname{Re}(z_i z_j z_k),\qquad i+j+k=0 .
\]

For each triangle use either \(t_i t_j t_k\le(t_i^2+t_j^2)/2\), or \(t_i t_j t_k\le(t_i^2+t_j^2+t_k^2)/3\) by the arithmetic-geometric mean inequality and \(t_q\le1\). For a fixed choice of \(p=2,3\), distribute \(|b|/p\) to each of the first \(p\) legs, counting repetitions, and fold opposite modes into the corresponding pair coefficient. Call the result \(d_q^{(p)}\). Then

\[
U\le\min_{p=2,3}\sum_q\max(0,d_q^{(p)}).
\]

**combinedBound** is this conservative upper bound on the pair-plus-triangle log term only. **quadraticAtPoint** and **cubicAtPoint** are the formal coincident-particle limits of those fields. The determinant vanishes there. A large bound alone cannot diagnose a second population.

**upper** is a different bound, evaluated at each tested configuration. Add the actual scalar envelope to Hadamard's determinant bound. For a gas with \(n_\sigma\) occupied real orbitals of spin \(\sigma\), pairing sines and cosines gives squared row norm \(n_\sigma/2\), hence an upper log determinant \(\sum_{\sigma:n_\sigma>0}(n_\sigma/2)\log(n_\sigma/2)\). For the tapered crystal at nonnegative Gaussian precision every entry has magnitude at most one. The log bound is \(N\log N/2\), also for the normalized positive-weight singlet quadrature by the triangle inequality. This bound survives singular determinant evaluations and backflow. It assumes these orbital normalizations and the unshifted pinned kernel.

## Stress families and decisions

Philox seed \(914827+N\) fixes four ordinary site jitters of widths 0.19, 0.28, 0.37 and 0.46. Use the same four jitters for whole-cell squeezes, slabs, partial and complete droplets, two-clump separations, and repeated occupancy of a subset of sites. The last family retains lattice phases while making near-neighbor sums large. For each sign of cubic coefficient, target the strongest nondegenerate triangle with opening-angle sine above 0.2. Snap site centers to simultaneous phase wells for the first two modes. The third phase follows from momentum closure. For a positive coefficient choose zero phases. For a negative coefficient put equal numbers at phases \(\pm2\pi/3\) on both independent legs. Each normalized mode is then \(-1/2\) up to a common translation before jitter, giving a product of \(-1/8\). Repeated occupation is always jittered. No higher-amplitude cases are removed by a start guard.

Compare the best ordinary log magnitude \(L_*\) with the stressed value \(L\). **adjusted** is \(2(L-L_*)+\log J\), where \(J\) is the Jacobian for the local displacement from fixed centers. A uniform scale \(t\) contributes \(2N\log t\), a slab \(N\log t\) and a translation zero. This compares infinitesimal neighborhoods. It omits the number and shape of competing basins and cannot establish their integrated probabilities.

* Investigate any point gain above 25 log units or adjusted gain above 50. These are deliberately large screening thresholds. Smaller persistent separations also merit a chain test.
* Treat a bound mismatch above \(10^{-6}\), an invalid reference, no evaluable stress row, or a failed determinant with **upper** above \(L_*\) as unresolved. The report distinguishes zero-sign returns from other failures. Check suspect rows with the independent evaluator and nearby jitters.
* Even for an empty flag list, launch separate chains from the largest stressed amplitudes, the highest cubic and raw gate cases, and ordinary coordinates. Track returns to the ordinary distribution in log magnitude, gate values, close-pair counts, motion and kinetic balance. Preserve stuck starts and compare blocked late-time estimates before combining. A rejected step or failed initialization is evidence to retain.
* If a trap is traced to the Fourier correction, test a smooth upper ceiling on the combined pair-plus-triangle term above its ordinary range, with derivatives included, then refit and retest. If a local neighbor square dominates, try the Q-15 per-electron cap instead. Any changed trial needs fresh independent chains.

