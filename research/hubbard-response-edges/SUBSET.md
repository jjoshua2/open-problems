# Fewer Hamiltonian evaluations for paired stripe comparisons

**Research only, 26 December 2026.** On a new 6×32 sample with 256 warm-up sweeps per chain, three weighted positions beat the sampled #287 single stripe by **0.000292 ± 0.000068** per site. We evaluated three component local energies per draw instead of eight. This is an estimator for comparing linear sums. An actual three-position wavefunction still needs all three of its component amplitudes, and a full verifier run still uses the verifier's Hamiltonian estimator.

[Design recorded before sampling](SUBSET_DESIGN.md) · [Selected components](subset1613.npz) · [Results](subset_results.csv) · [Recalculation on all components](LONGER.md) · [Earlier measurements](JOINT.md)

## The identity

On one orbit let v be the vector of eight signed translated amplitudes normalized to unit Euclidean norm and e their component local energies per site. Let P be the matrix of the cyclic linear combination, so $(Pv)_j=\sum_k t_k v_{j+k}$. The overlap and energy contributions of that orbit to the [mixture estimator](JOINT_REPLAY.md) are

$$
a_j=v_j(P^T P v)_j,\qquad
W=\|Pv\|^2=\sum_j a_j,\qquad N=\sum_j a_j e_j .
$$

This follows by moving P to the left in $(Pv)^TP(v\odot e)$. Individual coefficients can be negative. The identity uses the component local energies where the component amplitudes are nonzero. The generator stops on singular inputs. There was no exclusion of draws in this run.

Obtain W exactly from cheap amplitudes. Always include the index k of the largest $|v_k|$. Set $b=(E_{\rm ref}+e_k)/2$. For a set S with inclusion probabilities $\pi_j>0$, estimate

$$
\widehat N=bW+\sum_{j\in S}\frac{a_j(e_j-b)}{\pi_j}.
$$

For fixed sampled configurations the mean over selection is exactly N. In particular b is fixed across the selection randomization. For two states sharing the same sampled configurations and selections, both denominators summed across draws are also fixed. The resulting difference of ratios has the same conditional mean as the full comparison. Usual Monte Carlo ratio bias and possible mixing problems remain.

For each draw define $u=a_{\rm parent}/\overline W_{\rm parent}$, $z=a_{\rm trial}/\overline W_{\rm trial}$, using the two empirical mean norms over all draws. Favor indices with large

$$
\frac{|u_j-z_j|+.01(|u_j|+|z_j|)}{\sqrt{|v_j|}}.
$$

[The implementation](subset.py) normalizes scores, adds a small positive floor and forces the anchor to be included. Scale scores until the sum after clipping each probability at 1 is three. Lay the eight selection intervals end to end. Points spaced one unit apart with a common uniform offset hit exactly three distinct intervals with the prescribed marginals. The difference of the two coefficients concentrates effort where the states disagree. Estimating the two energies with independent selections would lose that cancellation.

## Selecting the budget

With the [archived orbits](subset.csv), integrate the conditional variance over the intervals between successive selection changes. For m actions use the proxy $(m/8)(1+V_{\rm selection}/\mathrm{SE}_{\rm full}^2)$. The selection offsets are independent across draws. The full standard error comes from whole-chain deletion. The proxy counts component Hamiltonian actions for comparable precision. It excludes Markov-chain generation, amplitude calculation and parallel overhead.

| 6×32 comparison | Actions per orbit | Proxy on 735 + 791 | Proxy on 933 | SE on 933, all → subset |
|---|---:|---:|---:|---:|
| Single vs adjacent | 3 | .450 | .415 | 50.2 → 52.8 |
| Single vs three | 3 | .454 | .428 | 72.7 → 77.6 |

SE units in the table are millionths of t per site. For the second row that is about **57% fewer actions at matched precision** under the proxy. At the same number of draws the calculation used 1,920 actions in place of 5,120, a 62.5% reduction. There is an important counterexample. On 6×16 for the difference between the full eight and the four even shifts the search kept all eight actions. The unfiltered difference is already very precise and the selection noise costs more than it saves. This method does not justify evaluating a nonlinear energy filter on a random partial sum.

## New trial

The independently started 1613 sample used 20 chains of 32 draws with three sweeps between draws, the frozen single-stripe checkpoint and 256 discarded sweeps. Random offsets used seed 2613. The primary comparison was against the three-position polynomial $1+\sqrt2 T+T^2$. The same selections were reused in both secondary comparisons. Gain is positive for lower energy. Errors use a chain jackknife with the original inclusion probabilities retained.

| Gain in millionths of t per site | All draws | First half | Second half | Range after deleting one chain |
|---|---:|---:|---:|---:|
| Three over one | **291.8(68.0)** | 163 | 430 | 248 to 314 |
| Two over one | 230.3(56.7) | 199 | 266 | 192 to 243 |
| Three over two | 61.5(35.0) | −36 | 164 | 47 to 83 |

The primary comparison cleared the prespecified three-standard-error screen. The secondary edge over two varied substantially between halves. The sample acceptance fraction was .12863. The selected-action run took 95.8 seconds in this environment, including 57.5 seconds for sampling. These are workload-specific wall times. [Sampling log](subset-sample.log) · [replay log](subset-results.log).

## Checks and replay

Before inspecting the new comparison we ran the implementation on 40 archived orbits. All 320 signs agreed, the largest log discrepancy was below $7\times10^{-12}$ and all 120 tested local energies matched the stored values. [Check log](subset-check.log). The [conditional-mean check](subset_exact.csv) also evaluates 7,680 orbit numerators across six comparison designs on the two 933 datasets. The largest discrepancy from summing all eight was below $1.1\times10^{-14}$.

The first two commands below use only NumPy and the archived arrays. The remaining commands need the compiled sampler from [the joint replay](JOINT_REPLAY.md). Use a fresh directory for regeneration and leave the archived files intact.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_WAIT_POLICY=PASSIVE
python3 subset.py
python3 subset_results.py
python3 subset_check.py
python3 subset_sample.py
~~~

The [generator](subset_sample.py) can reuse its own saved starts in a fresh run directory. To regenerate from scratch, start without either output archive. The [checked archive](subset1613.npz) contains configurations, log amplitudes, signs, inclusion probabilities, selection masks, sampled local energies and sampler diagnostics.
