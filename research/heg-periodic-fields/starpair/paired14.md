# Two-sided 14/30 paired check

Research sampling for X-heg14-star-pair. Compare the frozen [cycle](../modes/cycle-14_30.npz) from #52 with [star](../shells/star14_30.npz). The cell is cubic, periodic at Γ, seven up then seven down. All estimates use µHa/e. Positive gain favors star.

## Replay

From the HEG research root with NumPy, SciPy and g++ with OpenMP installed, run

```bash
export CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 OMP_WAIT_POLICY=PASSIVE
nice -n 18 python3 starpair/paired14.py pairPilot --seed 62401017 --chains 16 --burn 256 --count 128 --thin 4
nice -n 18 python3 starpair/paired14.py pairA --seed 62401018
nice -n 18 python3 starpair/paired14.py pairB --seed 62401019 --step .18
```

Keep the pilot separate. Each default production run has 32 chains, 1,536 transitions of warmup, four transitions per draw and 8,192 retained draws per chain. Work per default run is about 89 times pilot `run.seconds` plus setup and reporting. Budget roughly 40 MiB of scratch output and 1–2 GiB peak working memory per default run. Results record measured seconds and process peak KiB. Use `--check` with a distinct name for just compilation and deterministic validation. The script builds into a temporary directory and needs no old native artifacts or sample banks. Outputs `starpair/data/NAME.json` and `work/starpair/NAME.npz` use exclusive creation. If interrupted, preserve partial results and use another name.

The [driver](paired14.py) pins the December 26 audit hash for #52 and records both checkpoints and source hashes. The [native evaluator](paired14.cpp) specializes the SJB core in [gas.cpp](../gas.cpp), [wave fields](../wave/layer.cpp), [pair determinant](../nodes/node.cpp), [occupied-orbital dressing](../modes/dress.h), [quadrupolar backflow](../order/quad.h) and [distinct stars](../shells/moments.cpp). The bridge tests a common base vector, zero extra shell-flow coefficients in star, distinct node vectors and nonzero quadrupolar motion. It compares signs, magnitudes and directional derivatives with the original NumPy states in [modes](../modes/state.py) and [shells](../shells/state3.py), checks translations, wraps and same-spin exchange, tests both anchor Laplacians by finite differences of wavefunctions, and repeats the Ewald sum with a different splitting. Numerical derivative probes avoid poles. Every production draw is retained.

## Estimator

Write $P=D_0e^A$ for #52, $Q=D_1e^A$ for **star's determinant** using the #52 scalar, and $S=Qe^u$ for star. $u$ is the difference between the two log envelopes. The shifted nodes require both determinants. In scaled coordinates $x=R/r_s$, set $K=10^6/(2Nr_s^2)$ and $V=10^6V_{\rm Ewald}(x)/(Nr_s)$. Define $E_F=V-K\Delta F/F$ and $g_F=\nabla\log|F|$.

Draw from $M=P^2+e^{-2c}S^2$. Set $c$ to the median log-magnitude difference on 32 independent uniform points before starting the chains. For either fixed offset the ratio estimates target the same expectations. Define

$$
 w=P^2/M,\qquad v=e^{-2c}S^2/M,\qquad h=\mathrm{sign}(PS)\sqrt{wv}.
$$

The [smooth-factor identity](../order/joint.py) applied **only** between $Q$ and $S$ gives the raw paired saving

$$
 G=\frac{\langle w E_P\rangle}{\langle w\rangle}
 -\frac{\langle v(E_Q+K|\nabla u|^2)\rangle}{\langle v\rangle}.
$$

This uses integration by parts on a periodic cell. The second integrand is a variational energy estimator, distinct from the pointwise local energy of $S$. Compare both energies to the gradient-form estimates with $K|g_P|^2$ and $K|g_Q+\nabla u|^2$.

**Primary controlled estimate.** For $\mathbf j=Q\nabla P-P\nabla Q$, the product $PQ(E_P-E_Q)$ equals $-K\nabla\cdot\mathbf j$. Integrating $\nabla\cdot(e^u\mathbf j)$ over the torus therefore gives

$$
 \left\langle h\left[E_P-E_Q-K(g_P-g_Q)\cdot\nabla u\right]\right\rangle_M=0.
$$

The wavefunction products in this derivation extend through nodal surfaces. The signed cross term tracks the local kinetic difference from changing the nodes. Subtract its sample mean divided by $\langle h\rangle$ from $G$, with fixed coefficient one. This preserves the population contrast for nonzero overlap. Inspect signed normalization, sign disagreements, and minimum delete-chain mass. Keep `raw`, `cross` and `gain` together. The cross term should be consistent with zero. A small denominator, a precise nonzero cross term or a failed kinetic diagnostic calls for investigation. The variances of kinetic-balance diagnostics can be ill-behaved near nodes.

## Sampling and readout

One Philox stream initializes half the chains uniformly and half inside a cube with side 0.14 of the cell. Independent pilot-offset and production substreams are spawned from each run's seed. Every MALA transition uses $w g_P+v(g_Q+\nabla u)$ with clipped dimensionless drift, a randomized step within ±18%, and the full reverse correction. Wrapping the evaluated position preserves the unwrapped forward and reverse displacement pair. The target mixture covers pockets of both states. The independent runs change seed and step size.

[stats31](../guide31/stats31.py) recomputes the ratios jointly in each chain deletion. Inspect `stats.gain` with its block errors, adaptive-lag uncertainty, variance and absolute influence quantiles. `start` is uniform minus compressed and `time` is first half minus second. `mixing` reports rank and folded split R-hat. Weight ESS fractions precede autocorrelation. `nominalEffective` and `ESSperSamplingSecond` use the controlled-gain influence. The absolute-energy precision must be assessed separately. A research bridge cannot substitute for verifier measurements.

Scratch `rows` has axes chain, time, field. Fields are $\log|P|,\log|S|$, two signs, two kinetic estimators, two kinetic imbalances, unweighted local cross bracket, $u$, gradient cost, $V$, half log mixture density, $w,v$, minimum separation in scaled units, mean first-shell charge power divided by $N$, and the final-transition acceptance bit. `probes` stores scaled positions at the first, middle and last retained times.
