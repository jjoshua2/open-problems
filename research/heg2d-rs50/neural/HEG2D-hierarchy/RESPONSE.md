# A bounded motion correction for the square electron gas

**One fixed expression improved on the earlier motion-squared correction at all four exploratory sizes at rₛ = 30. It failed to generalize uniformly at higher density.** In particular, for 21 polarized electrons at 10, it lost 9.42 ± 2.47 µHa per electron to the simpler formula. The starting wavefunctions for these eight tests are plain SJB checkpoints without the positive displacement term in the [compression study](README.md). Each starting checkpoint was fitted for its own system. Only the added correction is shared.

## From a power series to a bounded expression

Use fractional coordinates $x$, box length $L=r_s\sqrt{\pi N}$, the six fixed [displacement weights](../HEG2D-transfer/state_transfer.py) and their spacing-scaled periodic field $D(x)$. Let $H=\nabla D$ be its symmetric derivative. Use the previous [density scaling](../HEG2D-density) with $\tau=18.9698943(r_s/50)^{3/2}$ and $\kappa=L^2/(2\tau)$. The exponent follows from a scaling assumption. Use $P=-\tau V_\ell$ where the central Ewald interaction is softened to $\mathrm{erf}(r/(4\sqrt\tau))/r$ for physical distance $r$. Configuration-independent constants cancel in normalized weights.

The hierarchy of scalar features is

$$
M_j=-\kappa D^T H^j D,\qquad Q=M_0,\qquad C=M_1.
$$

Each insertion can introduce another distinct particle through an incident edge. Repeated labels remain, so measuring a gain from $M_2$ alone would not isolate a pure five-electron term. If $T(u,v)$ contracts the fully symmetric second derivative of $D$ against $u,v$, the analytic gradient is

$$
\nabla M_j=-\kappa\left(2H^{j+1}D+\sum_{i=0}^{j-1}T(H^iD,H^{j-1-i}D)\right).
$$

[generate.py](generate.py) tests these gradients against finite differences and the values against diagonalization. The original [protocol](protocol.md) fitted through successive powers on the archived 21/75 and 37/40 polarized pilot samples, then used one coefficient set per model across all four 30 cases. The [locked coefficients](locked.json) and [initial results](transfer.json) preserve this attempt. The pilot distributions themselves are affected by the compression issue.

On the sampled configurations, adding $M_2$ to the refitted $P,Q,C$ model appeared to save 0.51 ± 0.32, 2.42 ± 0.49, 1.65 ± 0.46 and 2.21 ± 0.44 µHa/e at 21, 26, 37 and 42. **Reject this result as evidence of improved global energy.** In [cluster.py](cluster.py) we evaluated the complete starting wavefunction, correction and map Jacobian on contractions. The largest volume-adjusted log ratio exceeded 21,000 in every one of the four cases. The original unconstrained model named bounded in the archive also retained unrestricted polynomial terms and failed.

The previous rounded formula $2P+6C$ has a direct problem. A negative eigenvalue of $H$ makes the associated contribution to $C$ positive. On compressed 26, 37 and 42 electron configurations at 30, the maximum increases in the full log amplitude were about 280, 7,268 and 12,629. Including the squared amplitude, coordinate Jacobian and compression volume left log ratios of about 343, 14,172 and 24,814. We withdraw this formula.

Instead, constrain the spectral factor to be nonnegative for every real eigenvalue. [positive.py](positive.py) tried a square polynomial and a rational sum of squares on the two original pilots. The rational fit used $pP-\kappa D^T f(H)D$ with $f(h)=0.05+((a+bh)^2+c^2h^2)/(1+16h^2)$. It gave approximately $(p,a,b,c)=(1.657,0.456,4.019,0)$. After viewing the 30 comparisons we simplified it, including removal of the floor. The [follow-up plan](followup.md) fixed this expression for 10 and 20.

$$
A=\frac53 P-\kappa D^T f(H)D,\qquad f(h)=\frac{(1/2+4h)^2}{1+16h^2}.
$$

Cauchy–Schwarz on $(1/2,1)$ and $(1,4h)$ gives $0\le f(h)\le5/4$. The motion contribution is therefore between $5Q/4$ and zero for every configuration. This controls one term. It does not prove global stability of the full trial. Define $R_j=-\kappa D^T H^j(I+16H^2)^{-1}D$. Then $A=5P/3+Q-3R_0/4+4R_1$, the exact form used in [compact.py](compact.py). The [JAX implementation](state_response.py) solves the positive-definite system with right-hand side $(I/2+4H)D$. This dense solve adds cubic cost in particle count. The adapter is for unit duration and the inherited map supports 21 through 74 electrons.

For duration $d$, take $8d$ successive steps $z\leftarrow z+D(z)/8$, starting at $x$, to obtain $y$. Set $\Psi_d(y)=\Psi_0(x)\exp(d A(x))$. This changes the entire wavefunction. The control uses $P+Q$ at identical coordinates. The squared-amplitude importance ratio includes $|\det(\partial y/\partial x)|$. The compressed probes include that Jacobian and the contraction volume. The new form passed the finite test on all eight plain checkpoints. On the three older 37 and 42 cases the new form still failed until the separate baseline cap was applied.

## Energy comparisons

Positive saves energy in µHa/e. Errors are one estimated standard error on the paired change. The first four rows informed development. The final four tested the fixed expression. The last column uses only the second half of the chains, with a duration selected on the first half. A zero means the rule kept the starting state.

| N | rₛ | Full vs starting state | Full vs P + Q | Weight ESS fraction | Chosen d | Split check vs start |
|---:|---:|---:|---:|---:|---:|---:|
| 21 | 30 | +9.62 ± 3.88 | +2.02 ± 0.42 | .659 | 1 | +8.35 ± 5.50 |
| 26 | 30 | +23.41 ± 5.14 | +4.67 ± 0.60 | .591 | 1 | +17.77 ± 6.67 |
| 37 | 30 | +8.38 ± 6.11 | +3.23 ± 0.77 | .466 | 0 | 0 |
| 42 | 30 | +32.51 ± 6.50 | +5.05 ± 0.64 | .407 | 1 | +33.24 ± 9.70 |
| 21 | 20 | +19.64 ± 6.08 | −0.58 ± 0.59 | .678 | 1 | +19.36 ± 8.97 |
| 21 | 10 | −6.11 ± 27.67 | −9.42 ± 2.47 | .683 | ½ | −15.90 ± 17.82 |
| 26 | 20 | +50.90 ± 9.19 | +5.12 ± 0.84 | .607 | 1 | +46.48 ± 13.60 |
| 26 | 10 | +57.64 ± 29.91 | −3.25 ± 2.71 | .626 | 0 | 0 |

At 21 and 37 the electrons are fully polarized. At 26 and 42 the spins are balanced. Size and spin are confounded. For each case 32 independent uniform starts ran 2,400 warm-up proposals, then 80 saved draws per chain at stride 32. Opposite-spin exchanges were proposed every fourth move when possible. The paired calculation uses the [integration by parts estimator](../HEG2D-transfer) with analytic log-weight derivatives. For fixed map the energy integrand is quadratic in the amplitude coefficients, and the log weight is linear. The archive stores the coefficients of both, including the upper triangle of the kinetic quadratic form.

[results.json](results.json) includes both durations, maximum weights and per-chain mass. Relative ESS is the inverse of sample count times the sum of squared normalized weights. It ignores autocorrelation and unobserved regions. Errors use the larger of chain deletion jackknife and influence-function block errors through a full chain. The ordinary unranked split energy diagnostic ranged from 1.007 to 1.036. Mixing bias is possible, particularly for 37 and 42. No multiple-comparison correction, global overlap guarantee or official scoring is implied.

## Which change accounts for the loss?

[split_effect.py](split_effect.py) evaluates all four combinations of old and new pair and motion terms. On 21 at 10, changing only the pair coefficient lost 9.92 ± 3.07, changing only motion lost 26.99 ± 3.04, and changing both lost 9.42 ± 2.47. The interaction is large. Averaging each term’s marginal contribution over both switch orders gives +3.82 for the pair and −13.24 for motion. At 37 and 30 those values were +11.72 and −8.49. The decomposition is descriptive and order-averaged. It cannot assign a unique physical cause.

A useful next test is a single shared interpolation $A_\lambda=(1-\lambda)(P+Q)+\lambda A$. For $0\le\lambda\le1$ the spectral bound survives. On these same samples the best interpolants for 21 and 26 were about .055 and .352 at 10, .391 and 1 at 20, and 1 for both at 30. These optima were fitted after inspecting the results. They motivate testing joint density and spin dependence on another density with previously unseen configurations. No fitted interpolation is validated yet.

## Reproduction details

See [replay](README.md#replay) for quick checks. [check_state.py](check_state.py) tests output-space JAX values, translations, exchange signs and gradients against independent forward calculations for 21/10, 26/20, 26/10 and 42/30. Maximum log and gradient differences were each below $10^{-11}$. [check_units.py](check_units.py) checks four points each at 21/10 and 26/10 against Cartesian JAX Hessians and the full Ewald background. Local energies agreed within $10^{-8}$ µHa/e. The 10 sampler reused the compiled 20 box in fractional coordinates with separate radial coefficients, scaling kinetic energy by four and potential by two. The inherited finite Ewald grid, periodic truncations and possible changes to cusps remain approximations.

The eight plain checkpoints come from [patunz/qmbl-heg2d at 7ea9812](https://github.com/patunz/qmbl-heg2d/tree/7ea9812f993ef36a26f9329a588ad6525f91a86e/checkpoints), under Apache 2.0. For a new draw in a disposable copy, use the commands below. Keep the matching sibling directories. The supplied archives suffice for replay.

~~~bash
source env.sh
bash compile.sh
bash draw.sh
python generate.py 21_P_21_0_30 26_P_13_13_30 37_P_37_0_30 42_P_21_21_30
bash replication.sh
~~~

Regenerating the historical pilot and comparison archives also requires the original raw draw caches in HEG2D-transfer/data and the physics and arms caches in HEG2D-balance/balance. They are absent from the short replay. After reconstructing those upstream caches run the following.

~~~bash
python generate.py 21_P_21_0_75 37_P_37_0_40 648113 648114 648221 648222 fresh37_P_37_0_40 fresh37_P_37_0_75 fresh42_P_21_21_50
~~~

The hypothesis files and local hashes document the order of analysis. They are internal records, not an external preregistration. The archived pilot fits, later simplification, conditional errors and separate compression findings should be considered together.
