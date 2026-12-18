# What 3D brings back to the 2D electron gas

[Full tables](TABLES.md) · [Paired diagnostics](data) · [Frozen donor test](https://github.com/jjoshua2/open-problems/commit/1044baf7ca6cfb4139aca4c6e8f15b21e38f9f9b) · [Frozen wavelength test](https://github.com/jjoshua2/open-problems/commit/31b0b06756084dc9e9e9a7907de4301602c69b18) · [2D weights](weights.json) · [Replay](replay.sh)

**One fitted 3D amplitude helped all ten small 2D cases.** A matched 2D donor usually did better. The largest practical gain came from allowing the local and Fourier terms to compensate each other in the same optimization. At 113 electrons the local correction gained another **65.90 ± 5.80 µHa/e** when the eight Fourier amplitudes were freed. A single wavelength coefficient recovered **65.09 ± 6.00**. Their paired difference was **0.81 ± 1.33**.

These are CPU variational estimates with conditional sampling errors. The experiments establish no official record or physical optimum. Most candidates failed the extended uniform compression screen. No leaderboard verifier was run.

## What crossed dimensions

Use the [parent field](../README.md) in spacing coordinates. Remove each neighbor's self-contraction from the vector square so it contains only distinct neighbors. Keep a separate adjustable pair channel. Multiply the base wavefunction by $\exp U$ where

$$
U=L\left[1+(L/1.5)^6\right]^{-1/6},\qquad
L=\sum_j c_j(F_j-\overline F_j).
$$

The limiter first departs from the linear correction at seventh order and keeps the nodes fixed. It bounds the change in the log-density compression score relative to the base by six. The field width set is 0.48, 0.68, 0.95 and 1.35.

The [primary comparison](LOCK.md) holds the four smooth pair terms per populated spin channel and a scalar multiplying Grok's entire angular layer free on both sides. The treatment adds one coefficient times the 14-electron 3D field at $r_s=30$. On a polarized target the same-spin vector coefficient is $(c_{pp}+c_{aa}+2c_{pa})/4$. The donor's pair component lies in the free pair span. A diagonal kinetic penalty of 0.001 is applied in the fitted basis, so the precise regularization can depend on the donor coordinates. This is a small target refit using 6,144 configurations, with six fitted amplitudes for polarized cells and ten for balanced cells, plus centering.

* Against the matched pair model the gain was 0.42–31.09 µHa/e, positive in all ten predeclared cases. Against Grok's original layer nine point estimates were lower. The exception was 26/20 with a saving of −1.50 ± 2.00. The fully free vector fit saved 74.80 ± 4.36 at 26/10 and 35.87 ± 2.43 at 42/20.
* In the follow-up with equal fitting dimensions the 2D donor won 13 of 16 point comparisons. It used 26/20, except that the 26-electron targets used 42/20. The 3D donor beat a spin-blind Gaussian vector at width 0.68 in 15 of 16. At 113/10 the 3D direction beat the 2D donor by 3.80 ± 0.66 but lost to the single width by 1.22 ± 0.27. The data support the distinct-neighbor vector form more broadly than they support a unique donor.
* Simply projecting the unscaled 3D field away from the pair channel beat Grok in only three of ten point estimates. Allowing the pair terms and donor amplitude to move together mattered.

The donor fit used the first 192 retained frames per chain at seed 31000. The frozen predictions were tested on 32 new chains × 1,024 frames per case at 161000. The follow-up uses every fourth frame from these same tests and the six larger banks. This reuse makes the latter comparisons exploratory. Independent direct sampling at seed 171000 covered 21/20, 21/30, 21/40 and 26/10 with the single 3D direction and the six larger cells with the local model.

## A wavelength equation for larger cells

Use the eight-shell Slater–Jastrow–backflow bases in [Muse's archives](muse.json). These comparisons replace the transported layer, which changes nodes. They therefore compare to the untransported base and to each other. The local model includes pair and vector channels plus traceless tensors obtained by replacing $s$ with $s\otimes s-I|s|^2/d$ in the vector construction. The tensor contribution alone saved 11.84 ± 1.78 and 17.72 ± 2.49 at 113 and 114 electrons.

Let $m$ run through $1,2,4,5,8,9,10,13$. Add the following centered terms **inside the same limiter** as the local field, using one representative of each pair of opposite reciprocal vectors.

$$
L_{\rm shell}=\sum_m \delta p_m\left(S_m-\overline{S_m}\right),\quad
S_m=\sum_{|\mathbf h|^2=m}^{\rm half}\left(|\rho_{\mathbf h}|^2-N\right),\quad
\delta p_m=-p_m(\beta+\alpha\sqrt m).
$$

Here $p_m$ is the base coefficient. The scale model fixes $\alpha=0$, the slope model fixes $\beta=0$, the affine model fits both, and the joint model frees all eight $\delta p_m$. All reoptimize the local coefficients. A constant multiplier on its own misses part of the effect toward the last shell. The $\sqrt m$ factor is wave number in units of the first shell, so its amplitude need not stay fixed as the cell size changes. The archive uses both signs with a factor 1/2. A preliminary pilot that halved the coefficient again was discarded and the draws regenerated.

**Both locked predictions held by point estimate.** Joint beat local in all six fresh cells. The slope captured at least 80% in five, missing at 74/10 with 73%. The affine model recovered almost all of the improvement at 74/10. At 57/10 the free fit still won by 0.60 ± 0.22 over affine. Ratios above 100% reflect estimated energies and possible finite-fit overtraining. No significance test on the count is implied.

The large fits used 12 chains × 512 frames from 151000. The first paired comparison used 24 × 768 at 181000. The shape prediction was [written down](SLOPE.md) after seeing those fits. The second paired test used 24 × 512 at 251000. Independent joint-density estimates used 24 × 512 at 241000. Within each paired comparison we evaluate both corrections on the same draws using the [Dirichlet energy identity](../README.md) with their full gradients. Uncertainty on differences uses delete-one-chain jackknifing. The direct energy uses the chain-mean standard error. Shared seeds across systems and design choices made after inspecting development data are reasons to avoid pooling.

## Absolute energies and outstanding sampling risk

The table compares the direct joint estimates with the values reported by the corresponding entrants in µHa/e. Those PRs use different states, training budgets and sampling protocols. Differences between columns cannot be given the precision of a paired test. The last column counts positive scores at $c=0.85$ among 2,048 additional uniform probes.

N / rs | This study | Original PR | Positives
--- | ---: | ---: | ---:
37 / 10 | −84,878.05 ± 6.98 | [53](https://github.com/quantum-many-body-leaderboard/open-problems/pull/53) −84,833.71 ± 35.85 | 51
57 / 10 | −84,593.50 ± 5.45 | [54](https://github.com/quantum-many-body-leaderboard/open-problems/pull/54) −84,462.28 ± 60.20 | 16
74 / 10 | −85,394.48 ± 13.19 | [55](https://github.com/quantum-many-body-leaderboard/open-problems/pull/55) −85,279.80 ± 39.01 | 7
74 / 20 | −46,277.62 ± 4.26 | [57](https://github.com/quantum-many-body-leaderboard/open-problems/pull/57) −46,235.67 ± 23.95 | 8
113 / 10 | −84,539.39 ± 11.40 | [63](https://github.com/quantum-many-body-leaderboard/open-problems/pull/63) −84,270.37 ± 102.98 | 1
114 / 10 | −85,293.80 ± 11.82 | [56](https://github.com/quantum-many-body-leaderboard/open-problems/pull/56) −85,275.77 ± 58.38 | 0

The two most promising point differences are 113/10 and 74/10. Both failed the enlarged screen. The only large joint state clear on both uniform panels, 114/10, is statistically unresolved against its PR. The [extra panel](data/probes.json) found identical counts in the uncorrected bases. At 37/10 one positive probe disappeared and one appeared. In the other five cases the positive sets were identical. All ten small 2D primary comparisons passed the chain and weight tests but failed the frozen all-negative uniform condition. The base had the same 30 failures in 640 probes at 0.85. The 512 equilibrium probes per small system had none. Conditioning on normal equilibrium draws can miss rare regions.

For a centered periodic cell and $B_c=2\log|\psi(cx)/\psi(x)|+Nd\log c$, a change of variables gives $\mathbb E_{|\psi|^2}\exp B_c=\Pr(x\in c\,\mathrm{cell})$. For translationally invariant states, averaging analytically over translations replaces the indicator by the product over axes of $\sum_g\max(g-(1-c),0)$, where $g$ are gaps between sorted fractional coordinates on a circle. This avoids division by nodal values. At 21/20 the resulting estimate was about $1.39\times10^{-5}$ for the 3D direction at $c=0.85$. At 37 and 42 no such events were resolved. [These estimates](data/contraction.json) address a different question from the worst uniform probe and do not waive it.

## What transferred poorly

For the 74-electron transfer from 10 to 20, scaling the entire added field by $(20/10)^p$ left the following costs versus a full target fit. All values are µHa/e on the same 181000 bank. The target base already includes Muse's density scaling.

Power | Cost
--- | ---:
0 | 31.69 ± 2.79
1/2 | 30.78 ± 2.94
1 | 42.22 ± 3.43
6/5 | 49.88 ± 3.54
4/3 | 55.90 ± 3.56

The one-amplitude fit on training chains implied $p=0.093$. Optimizing on the evaluation bank itself gave $0.289\pm0.048$ retrospectively, conditional on the donor, centering and fixed shape. The training objective includes a small ridge penalty. Even four target amplitudes for pair, vector, tensor and shell blocks left 29.92 ± 2.50. Neither power is a transferable replacement for the earlier 3D projection exponent, which described a different observable. The 37 to 113 size jump at fixed radius left 95.67 ± 3.71 after four adjustments. For high precision, allow the shapes to change.

## Back to 3D

Use $v_a=1-\cos(kx_a)$, replace the periodic distance with

$$
t_6=\sum_a\frac{v_a+v_a^2/6+2v_a^3/45}{k^2},\qquad s=\nabla t_6.
$$

The distance agrees with $|x|^2/2$ through degree six near contact. The new 14-electron vector fits used 32 × 512 frames at radii 30, 60 and 80. We linearly interpolate the coefficients to 40 and 70, and extrapolate the 60–80 secant to 90. The older Gaussian spectrum uses a fitted amplitude at every target, so the full states at 40, 70 and 90 use target information.

On independent direct draws at seed 211000, reweighting back to the previous combined state gave **10.97 to 14.17 µHa/e** lower energies across the six radii. The common reference for this reverse comparison is the base with its fixed spectrum. Each arm pays its own squared-gradient cost relative to that reference. On seed 201000 the geometry-only comparison keeps the smooth limiter, widths and budget matched. It favored sixth order at all six point estimates. At 90 the forward weight ESS was 0.146, below the 0.15 threshold. Reverse ESS was 0.870. All six uniform panels failed the compression rule.

In 2D the matched vector-only geometry change gained 0.64 ± 0.09, 0.58 ± 0.07 and 0.38 ± 0.05 at the three 21-electron radii, yet lost 4.18 ± 0.35 at 113/10. Adding the tensor changed the latter result to a gain of 1.92 ± 0.46. These geometry comparisons omit Grok's additional angular terms. The main 2D results retain second order.

## Computation and reproduction

The fixed-base ratio needs one set of base local energies. The fit caches feature-gradient Gram matrices, avoiding new determinants and local-energy evaluations during the optimizer iterations. Neighbor contractions take quadratic work at fixed width count. The joint sampler reuses the base structure factors. Freeing all eight amplitudes added little measurable evaluation cost once the local terms were present. Reducing the number of fit parameters primarily reduces optimization dimension. It does not eliminate the cost of computing the local features.

[One-thread medians](data/timing.json) are microseconds per configuration on this Xeon Platinum 8573C environment, nine batches of 32 after one warmup in randomized order. These include value, gradient and the energy estimator. They exclude sampling transitions and JAX compilation.

N | Base | Local | Joint
--- | ---: | ---: | ---:
37 | 435 | 664 | 674
74 | 1,653 | 2,685 | 2,684
113 | 7,441 | 9,759 | 9,461
114 | 4,273 | 6,481 | 6,521

Run from the parent directory in a disposable checkout with Python, NumPy, SciPy and g++ with OpenMP. The scripts restore the pinned [parent inputs](../inputs.json) and [six new inputs](muse.json) and verify SHA-256. The short command builds and tests all 16 square and six cubic states. Full replay writes new banks in the sibling banks directory and regenerates the tables. Frozen small parameters remain fixed. Platform-dependent floating point can change individual Monte Carlo trajectories.

~~~sh
bash return/replay.sh
bash return/replay.sh --full
~~~

Use [evaluator.py](evaluator.py) with params_for(113,10,"joint") and make(113,10) for the square candidate, or [evaluator3.py](evaluator3.py) with the parent module on the Python path for the cubic candidates. Positions are Cartesian bohr. The 2D variants include pairs3d, pairs2d, onewidth, both and all. Large variants also include joint, scale, slope and affine. These standalone NumPy checks cover translations, exchange, wrapping, log values and selected directional derivatives. The optional JAX entry points remain untested. [An independent Ewald sum and a finite-difference divergence](data/audit.json) on one base configuration per large cell agreed within 0.000001 µHa/e. This checks the implementation at the probes only.

The [data directory](data) contains compact chain summaries, fitted models and contrasts. In by_trial[A][B], gain is the energy of B minus A. sampling_primary addresses the leading comparison in the file. The table generator checks individual contrasts. Identically zero self-comparison split scores in direct3 are stored as null. Raw trajectories are regenerated by the scripts. The benchmark eligibility rules and official verification remain separate from these research screens.
