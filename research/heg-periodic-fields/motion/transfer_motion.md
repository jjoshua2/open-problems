# Transfer the matched 128/31 Fourier increment

Research only. [transfer_motion.py](transfer_motion.py) tests the coefficient-transfer hypothesis from [the refit protocol](refit.md). It requires the **matched 128/31 Refit** as source. The earlier Cross models used different force banks and do not enter this transfer.

## Fixed law

Treat the polarized fluid and crystal separately. Write $w_{N,r,D}$ and $w_{N,r,R}$ for their D and Refit Fourier vectors at $r=r_s$. The source innovation is $u=w_{128,31,R}-w_{128,31,D}$. Keep the target D determinant, backflow, local amplitudes, gate settings, mesh and twist treatment. Change only its Fourier vector,

$$
 w_{N,r,T} = w_{N,r,D}+\sqrt{r/31}\,B_Nu,
 \qquad B_{128}=I,\quad B_{64}=P^+ .
$$

The square root is a preselected hypothesis for a correction to a trained log amplitude. It is not an exact density law. At 128 the knot lists must match in order and content. At 64 the rectangular matrix $P$ is built by [expanding](../day/densities.py) every unit vector of the 64-cell **mesh** on the 128-electron torus. Here “64” names the cell used to define the knots. It has 95 coefficients. Both bases in this expansion are evaluated at 128 electrons. The transfer then uses those same coarse coefficients with the 64-electron basis at the target, including its own $N$ normalizations.

The forward interpolation is exact for a vector defined by the coarse rule, including its extension off the convex hull. The inverse transfer is **approximate**. It minimizes $\|Pv-u\|_2$ in the unweighted coefficient coordinates with a minimum-norm solution and a relative singular cutoff of $10^{-10}$. The code checks that pair and triangle subspaces do not mix, that constants prolong to constants, and that the coarse evaluation of the recovered vector agrees with its full-mesh expansion in value, gradient and trace. It records rank, singular cut, a matrix digest and each subspace's residual norm. A small forward round-trip error does not mean the residual is small. A coefficient-space projection does not optimize wavefunction distance or energy.

Model creation reads the two source D and Refit pairs, the source Refit training manifests, and each target D. It does not read local target Refit vectors or candidate test banks. This tests transfer of the last update only. Target D already contains earlier local optimization. No X measurements are used.

## Run

Use the research root, the ordinary grid CPU libraries, and the [matched training products](refit.py). The command below creates all seven target pairs once the two matched 128/31 source models exist.

```bash
source motion/env.sh
nice -n 18 python3 motion/transfer_motion.py make
```

Supply one or more `--cell N RS` selections to restrict creation. Models are saved as `day/data/mx{G,C}{N}r{rs}Transfer.json`, with same-named diagnostics under `motion/data/`. The optional separate source control uses `make --cell 128 31`. It should reproduce the 128/31 Refit itself.

The holdout must consist of **fresh direct Refit banks** at the target, with both twists and both phases for each stage. Use [direct.run](direct.py) with projection enabled. For example, the following draws two batches at one cell. Skip this sampling step if they already exist. The stage tags are independent of the historical D bank names.

```bash
nice -n 18 python3 - <<'PY'
from direct import settings, run
n, r = 64, 30
for stage in ("R0", "R1"):
    for p in "GC":
        for t in range(2):
            run(settings(p, n, r, stage, t, fit=f"mx{p}{n}r{r}Refit"))
PY
nice -n 18 python3 motion/transfer_motion.py test --cell 64 30 --stage R0 R1
```

Omit `--cell` to score the seven targets. Use `test --cell 128 31 --stage R0` for a separate source-control batch. Output is `motion/data/transfer64r30R0R1.json` in the example. Existing outputs are never overwritten. Diagnostics include model and code hashes, individual jobs, per-twist and per-stage estimates, and a pooled comparison. A selected stage must match its recorded configuration. Seeds and coordinate hashes must be disjoint from training and from other holdouts at the same cell. The code checks both projection records against their archived energy estimates.

## Paired estimator and checks

For a candidate D or Transfer let $J=(w_{\rm candidate}-w_R)^T O(X)$, with $O$ the periodic translation-invariant Fourier features. The determinant and all other parameters agree exactly. Multiplication by $e^J$ commutes with projection. With $K=10^6/(2Nr_s^2)$, integration by parts gives the exact population identity

$$
 E_{\rm candidate}=
 \frac{\mathbb E_R[W e^{2J}(E_{L,R}+K|\nabla J|^2)]}
 {\mathbb E_R[W e^{2J}]}.
$$

Here the expectation is over the actual draw and shift procedure. $W=1$ for the direct fluid. For each crystal estimator $W$ is the original signed weight, $E_{L,R}$ averages its two endpoint energies, and the same $J$ and gradients apply at both endpoints. See [the signed derivation](../guide31/method.md). The conventional crystal estimate is primary. The bounded shifts on the same configurations are a correlated diagnostic. Subtract one maximum over the entire bank before exponentiation. Report pure amplitude overlap, full signed weight fraction, maximum relative weight and minimum delete-chain mass.

The code separately checks the pointwise product rule on the middle draw of the first and last chains, including two fixed opposing translations per draw,

$$
 E_{L,\rm candidate}(X)-E_{L,R}(X)
 =-K\{\Delta J+2\nabla\log|\psi_R|\cdot\nabla J+|\nabla J|^2\}.
$$

The sign is unchanged. The directly evaluated log, gradient, trace and local energy changes must agree with this rule. The two translations test invariance of the Fourier correction without assuming invariance of the pinned crystal. These are deterministic evaluator checks. They are not fresh candidate energy measurements.

## Interpretation

`RefitGain` is $E_D-E_R$, `TransferGain` is $E_D-E_T$, and `RefitAdvantage` is $E_T-E_R$. Positive advantage favors the local refit. Every contrast uses joint chain deletions with both ratios recomputed. [stats31](../guide31/stats31.py) also gives paired influence block errors, lag estimates, tails, time and start splits. Equal weights apply across twists and independent stages. Each field's `gap` is fluid minus crystal. For a gain this is the extra saving in the fluid. For an energy it is the variational contrast itself. The `bounded` fields change only the crystal shift estimator. The two projections must not be counted as independent samples.

The proposed law has no tuned multiplier on these holdouts. Preserve any losses or overlap failures. Treat low effective fractions, long tails and conflicting repeats as unresolved until checked with independent candidate draws. Conditional precision on a paired change cannot be assigned to either absolute energy. Testing several targets with the same 128/31 source does not give independent evidence about uncertainty in that source fit.
