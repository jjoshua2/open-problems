# Matched Fourier refit across the D states

Research only, X-heg-cross-motion. The experiment asks how much the same scalar update helps both polarized phases on each cell. [refit.py](refit.py) estimates its own direction at every target. This tests transfer of the **training rule**. An independent test of **coefficient transfer** is described separately below.

## Frozen training inputs

The starting state is `grid{G,C}{N}r{rs}D`. Only its Fourier weights change. The cell, twist conventions, cusp, short-range gates, crystal orbitals and backflow stay fixed. Read each model and matching ordinary day banks against [the historical integrity results](../grid/data/integrity.json). The code checks shapes, seeds, digests, chain identities, charge movement and pinned energy, kinetic residual and potential at two times in every chain. Both twists share one update. The primary arm set is 64 at $r_s=30,31,32,33$ and 128 at $30,32,33$. Running 128/31 through the same protocol supplies a matched calibration distinct from [the original Cross](../guide31/method.md).

Use the following data **only for training**. Exclude all X measurements from every solve.

| Stage | Sampler | Draws per chain per twist | Use |
|---|---|---:|---|
| T | Jittered HMC | 3584 | First force |
| U | Jittered HMC | 4096 | Second force |
| V | Crowded and disordered Langevin starts | 24 of 3072 | Kinetic metric and step cap |

Each phase gets 12 chains at twists 10 and 11. Across both twists the two forces use 184,320 saved configurations and the metric uses 576. The V points are centered in equal time intervals. These are equal sample budgets for this **additional** step. The D states have different training histories. Effective sample sizes, runtime and crystal projection noise can also differ.

All fluid rows carry weight 1. The crystal uses signed [bounded shifts](../grid/bounded.md) for both forces and the metric. All target cells have these shifts for T and U. V has only partial historical coverage, so the script draws new shifts on all selected V points, with independent Philox seed equal to the V sampling seed plus 14,300,000. The T and U bounded shifts use the existing offset 7,100,000. Their original standard projected estimates check bank provenance only. Do not combine the two projections as independent data. The bound controls the absolute weight, while a small mean sign or a few large weighted forces can still destabilize a fit.

## Equation and shrinkage

Let $O$ contain the real pair and Bragg-triangle density functions of the complete cell-specific mesh, and $J=d^\mathsf{T}O$. Each component is invariant under global displacement, so $\exp(J)$ commutes with zero-momentum projection. The crystal score $O$ and its spatial gradients are the same at either translated endpoint. Use the signed product weight and the average endpoint local energy. For the fluid, use its ordinary local energy. At fixed twist define

$$
f = \langle (E_L-\langle E_L\rangle_w)O\rangle_w,\qquad
G_{ij}=\frac{10^6}{2Nr_s^2}\langle\nabla O_i\cdot\nabla O_j\rangle_w,
\qquad \langle F\rangle_w=\frac{\sum wF}{\sum w}.
$$

The true directional derivative is $2f^\mathsf{T}d$ in µHa/e. Integrating the kinetic cross term gives the exact changed-state numerator with weights $w\exp(2J)$ and energies $E_L+10^6|\nabla J|^2/(2Nr_s^2)$. Approximating the energy change by $2f^\mathsf{T}d+d^\mathsf{T}Gd$ omits curvature involving energy fluctuations. Each bank uses its own normalized moments, then the two twist estimates are averaged equally. The fast [values kernel](../guide31/values.cpp) is checked against the derivative implementation on all metric points.

Write $D$ for the positive diagonal of the metric with $|w|$ replacing $w$ in both numerator and denominator. Only the preconditioner uses this replacement. Define
$$
\lambda=.05+\max(0,-\lambda_{\min}(D^{-1/2}GD^{-1/2})),\qquad
R=(G+\lambda D)^{-1},\qquad d=-R(f_T+f_U)/2.
$$

A single-bank quadratic score rewards its own fitting noise. With independent forces and an independent metric, use the off-diagonal score $A=f_T^\mathsf{T}R f_U$. Under unbiased sampling its expectation conditional on $R$ is the common signal $f^\mathsf{T}R f$. The empirical normalized ratios have finite-sample bias. With just two forces the off-diagonal estimate can be noisy. The reported delete-chain SE for $A$ removes one chain in each of four independent force banks in turn. It fixes the V metric and cannot quantify uncertainty on the final energy or selected step.

Set $c=d^\mathsf{T}Gd$ and $s$ to the maximum of the ordinary and absolute-weighted standard deviations of $O^\mathsf{T}d$ on either V twist. Keep the parent if $A\le0$ or $c\le0$. Otherwise set $\alpha=\min(1,A/c,.15/s)$ and add $\alpha d$ to the parent Fourier coefficients. The logged $2\alpha A-\alpha^2c$ is a quadratic-model prediction. Further data are required to establish a gain. This differs from the earlier 128/31 Cross estimate, whose three W, X and Y forces each used 8192 draws per chain, a different projection proposal and a T metric.

## Commands and resources

Run from `research/heg-periodic-fields/` with intact D models, T/U/V day banks and T/U crystal `work/grid/shiftKEY.npz` files. Standard grid shared libraries and the guide31 values kernel are needed. If missing, build the libraries from the grid build stage and compile the values kernel alone. The full guide31 fitting driver is unnecessary.

```bash
source motion/env.sh
mkdir -p work/guide31
nice -n 18 g++ -O3 -std=c++17 -march=native -shared -fPIC -fopenmp \
  guide31/values.cpp -o work/guide31/values.so
nice -n 18 python3 motion/refit.py
nice -n 18 python3 motion/refit.py --cell 128 31
```

The first Python invocation fits the seven targets. The second is a separate 128/31 calibration. Use repeated `--cell N RS` and optionally `--phase G` or `--phase C` to select missing fits. Models and diagnostics use the same basename `mx{G,C}{N}r{rs}Refit.json` in `day/data` and `motion/data` respectively. The script checks required paths before fitting and refuses to overwrite either output. Publication is exclusive per file. A crash between the two files requires inspecting and preserving the partial output. Estimated four-core budget for the seven targets is 3–12 minutes wall time and roughly 0.5–1.5 GiB peak memory, subject to load and filesystem speed. The prior 128/31 [gas](../guide31/data/stepG.json) and [crystal](../guide31/data/stepC.json) used larger force samples. Timings from these new fits are recorded separately.

## Separate coefficient-transfer test and holdout

Freeze this optional comparator before scoring. For each phase independently define $u=w_{\mathrm{Cross},128,31}-w_{D,128,31}$ from the original saved models. At 128 apply $\sqrt{r_s/31}\,u$ as a change on top of the target D state. This transfers only the increment. For 64, let $P$ map the 64 knot vector to full 128 knots through [Basis.expand](../day/densities.py) with N=128, source mesh 64 and target mesh 128. Use the minimum-norm least-squares compression $P^+u$ and the same density scaling. Specify the pseudoinverse threshold, e.g. relative singular cutoff $10^{-10}$, before scoring. The map uses no target forces. The D states still contain local target training. This comparator is a hypothesis, outside the implemented refit. The original Cross increment has already benefited from the larger 128/31 training budget. A fairer matched-source variant can use the 128/31 Refit increment instead, specified separately.

For a paired screening comparison, use new D draws at every target and evaluate unchanged D, Refit and the frozen transfer candidate on identical configurations. For the crystal recompute the two weighted ratios within each chain deletion. Track weight tails, sign, minimum leave-out denominator and paired influence variance. Keep equal twists. Report the change in the fluid–crystal gap separately from both absolute energies. Repeat selected updates with fresh independent direct chains, both kinetic diagnostics, signed translation checks, time and start splits, and block errors. Earlier D contrasts already used T/U/V, so they cannot serve as an independent held-out gain comparison for Refit.
