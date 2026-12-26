# Endpoint forecasts for matched polarized Refit trials

Research only, X-heg-cross-motion. This reuses the [earlier density laws](../grid/plan.md) and [linear prediction code](../grid/report.py) with a new [matched amplitude step](refit.md) and fresh R0 and R1 measurements. The prior D grid and the Cross result at 128/31 informed the question. The prospective check concerns these specific Refit measurements. Preserve all four rules regardless of how the older trends looked.

## Freeze, then score

Work from the research root. With the corresponding direct banks already present, make endpoint readouts first. Freeze before inspecting the middle Refit measurements. The first command block needs no target files.

```bash
source motion/env.sh
for n in 64 128; do
  for r in 30 33; do
    nice -n 18 python3 motion/readout.py "$n" "$r" R0 R1
  done
done
nice -n 18 python3 motion/forecast.py freeze
```

Skip repeated readout commands for existing summaries. Keep `motion/data/forecastFrozenR0R1.json` and the exact referenced summary files intact. After the freeze and once all four remaining cells are available, use

```bash
for n in 64 128; do
  for r in 31 32; do
    nice -n 18 python3 motion/readout.py "$n" "$r" R0 R1
  done
done
nice -n 18 python3 motion/forecast.py score
```

[forecast.py](forecast.py) uses just NumPy and the standard library, with no sampling or raw bank reads. Each action should take seconds with one CPU thread and well below 0.5 GiB RAM. The separate [readout](readout.py) does read raw banks. The forecast and score outputs use exclusive creation. Scoring reproduces the entire freeze, including hashes of this script and all endpoint summaries, before opening the middle measurements. Use the same numerical environment for that equality check. The resulting `motion/data/forecastScoreR0R1.json` also stores the frozen artifact hash. These checks enforce data separation inside the forecast, without establishing who saw other files or when.

## What changes with density

Let $r=r_s$, $D=E_G-E_C$ in µHa/e, $H=T_G-T_C$, and $V=D-H$. Negative $D$ favors the fluid. At fixed $N$, twist, scaled coordinates and trial function, the energy is

$$
 E(r)=\frac{10^6}{N}
 \left(\frac{\langle-\nabla^2\rangle}{2r^2}+
       \frac{\langle U\rangle}{r}\right),
$$

where $U$ includes the periodic Coulomb background at unit scaled density. The same scaling holds for a fixed signed translation projector. Consequently $Q(r)=r^2D(r)$ is affine for a frozen pair of states. Separate local refits can change both terms. Changing even the cusp or the crystal width breaks the frozen-state hypothesis. The measured kinetic component here is the local Laplacian estimate, so a residual kinetic imbalance also merits inspection.

* `linearQ` predicts $[(1-u)30^2D(30)+u\,33^2D(33)]/r^2$ with $u=(r-30)/3$.
* `logDensity` predicts $(1-v)D(30)+v D(33)$ with $v=\log(r/30)/\log(33/30)$. Using number density proportional to $r^{-2}$ gives the same fractional log coordinate. This interpolates a scalar gap. The endpoint **probability-density** interpolation in [phase.md](../competition/phase.md) requires separate cross-evaluations of wave functions.
* `frozen30` and `frozen33` use each $a=30,33$ individually. The fixed-state prediction is $(a/r)^2 H(a)+(a/r)V(a)$. Equivalently use the tangent $Q(a)+(r-a)a[D(a)-H(a)]$ divided by $r^2$. At the anchor this implies $D'(a)=-[D(a)+H(a)]/a$. A difference between variational upper bounds has no one-sided error guarantee.

For each rule the script brackets a candidate zero using its own predictions at 30 and 33. Write $A$ and $A+B$ for endpoint predictions in $Q$ units, or in $D$ for `logDensity`. A zero has coordinate $u_*=-A/B$. Report $30+3u_*$ or $30(33/30)^{u_*}$ respectively. The frozen formula also gives $-aH(a)/V(a)$. Roots outside the interval and denominators within three chain or block errors of zero get a status only. The joint first-order derivative is $d u_*=-(dA+u_*dB)/B$. A bracket of central estimates alone cannot establish an actual sign reversal. The root error is a delta-method sensitivity. [readout.py](readout.py) additionally reports exact chain-deletion errors for individual fixed-state roots.

## Joint uncertainty and interpretation

Each cell consumes `gap{N}r{r}R0R1.json` and the eight matching `stats_mx{G,C}{N}r{r}{R0,R1}{10,11}.json` files. For each phase, batch and twist the script recomputes $E,T,V$ by dividing sums of signed numerators by the corresponding total weight, repeating each ratio after deleting one chain. With $m$ chains and deleted vectors $z_i=(E_i,T_i)$, the covariance is $(m-1)\sum_i(z_i-\bar z)(z_i-\bar z)^T/m$. It must reproduce [stats31](../guide31/stats31.py) and the pooled readout. At each common fixed block length, the shared denominator and identical block partition imply

$$
 \operatorname{Cov}_b(E,T)=
 \tfrac12[\operatorname{Var}_b(E)+\operatorname{Var}_b(T)-\operatorname{Var}_b(V)] .
$$

This identity applies to the linear block influences. Adaptive lag windows need separate joint estimation. For each derived row the block maximum is taken after propagating a complete common block length. No mixing of the largest marginal errors.

R0 and R1 receive equal weight. Twists 10 and 11 appear separately and with equal weights in `all`. Each phase enters with its sign. Independent job covariances add with squared coefficients. The script rejects repeated sampling streams or repeated path identifiers. Errors are conditional on fixed trained states and the independence of the fresh jobs. The `audit` entries point back to the readout diagnostics via cell names and count its flags. Inspect arm-level kinetic balance, long tails, time and start splits, and paired bounded-shift agreement there before interpreting a residual. The bounded projection uses the same original configurations.

Entries use `value = [estimate, chainSE]` and `maxBlockSE`. The score uses observed minus forecast throughout. For linear rows $L$, shared inputs contribute once through $L\Sigma L^T$. The pooled `joint.names` and `joint.chainCov` refer to predictions at freeze and residuals at score. For example the variance of a difference between residuals is $C_{ii}+C_{jj}-2C_{ij}$. The target cancels for two methods on the same cell. Both middle densities share the endpoints. The `128minus64` entries are direct finite-size contrasts, making this covariance intentionally singular. Treat marginal errors as pointwise and preserve twist reversals. These two sizes alone do not identify a thermodynamic crossing or an intermediate phase.
