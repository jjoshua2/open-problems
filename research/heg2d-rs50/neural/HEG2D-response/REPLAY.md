# Replay and methods

Run in this directory with sibling research folders from the same commit. The CPU environment used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, Numba 0.68.1, JAX and jaxlib 0.12.1, Matplotlib 3.10.8 and g++. The replay needs no network or new chains. It checks the manifest, recomputes JSON estimates from arrays, and runs finite compression tests. The small hash records document the internal test sequence. They have no independent timestamp.

~~~bash
bash replay.sh
~~~

For the slower separate numerical checks and plots use

~~~bash
source env.sh
bash ../HEG2D-hierarchy/compile.sh
python checks.py
python -c "from checks import test; from candidate import long; test('n50_1.0',2.,long)"
python plot.py
python scaling_plot.py
~~~

The analytic neural starting energy agreed with an independent JAX Cartesian Hessian using the same potential within 0.000001 µHa/e on four points each at (30, half), (40, full) and (50, zero). Both plain starting energies agreed within 0.000000002 µHa/e on the probes. We checked exchange sign, periodic translation, output log amplitude and inverse-map gradients. The 16-step candidate had maximum log discrepancy below 7e-13 and gradient discrepancy below 5e-12. These comparisons test implementation consistency. The two fresh runs share the energy estimator.

Enable JAX x64 and source env.sh for the research adapters. [candidate.py](candidate.py) exposes build(instance) for the balanced 26/50 trial with [the unchanged weights](../bf2_frozen.npz). [state.py](state.py) exposes build for the eight-step full-strength neural trials at 30, 40, 50 and the plain cells at 5. The inverse uses fixed-point iteration per step with an implicit derivative. These are research adapters for square Γ cells.

## How samples were obtained

- At each neural density we held the fractional nodes fixed and changed the log amplitude. With $\rho=r_s/50$, scale the smooth Jastrow by $\sqrt{\rho}$, except for the capped term. Add $\gamma(\rho-\sqrt{\rho})L_{50}t(1-t)^8/2$ to the short-range radial term for $t=2r/L\le1$, with parallel and opposite cusp slopes $1/3$ and 1. [draw.py](draw.py) verifies those slopes. Multiply the [capped term](../HEG2D-repair) $S=\sum_i C_4(W_i)$ by strength $\alpha$ after applying the cap. We sampled at $\alpha=1/2$ with 24 chains, half initialized uniformly and half contracted by 0.14. Warm up 2,600 moves, then retain 120 draws per chain at stride 24. Use the first 12 chains for coefficients and the last 12 for evaluation.
- [build_neural.py](build_neural.py) reweights by $\exp(2(\alpha-1/2)S)$ and includes the quadratic change in the baseline energy plus its cross terms with the trial gradients. It compares the expansion with the original routine at strengths 0, 0.5 and 1 on 32 samples per density. At 50, the reweighted starting energies differed from prior direct estimates by −0.15 ± 5.21 at full and −0.69 ± 9.84 at zero. Midpoint energy R̂ reached 1.021. The five strengths at each density reuse chains.
- Plain cells at 5 use [patunz checkpoints](https://github.com/patunz/qmbl-heg2d/tree/7ea9812f993ef36a26f9329a588ad6525f91a86e/checkpoints) and the same square Γ instance convention as [the prior study](../HEG2D-repair). See the [license](../../LICENSE). We used 32 chains with 2,400 warm-up moves and 80 retained draws at stride 32. Split them 16/16. The half-duration regeneration checks the saved starting energies and full-duration log Jacobian and energy intercept against the original trajectories. The [12 earlier plain cases](../HEG2D-repair/prediction.json) use archived series and inherit their sampling limitations, including starting-energy R̂ up to 1.057 in the prior four-case test.
- [extend.py](extend.py) reproduces the two earlier durations to 1e-6 on all 7,680 direct capped draws before keeping the longer series. Selection of the rounded 16-step form used this exploratory scan. The [first comparison](bridge.md) and [repeat](repeat.md) use fresh chains. For a trial with map $T_d$, set $w_d=2dA_d+\log|\det J_{T_d}|$. Sample the capped density times $\exp((w_1+w_2)/2)$ in preimage coordinates, the geometric mean of the two trial densities there. The inner 16 moves are a reversible mixture under the cap. Accept the block using the change in the mean log correction. Every 30th block starting at zero also propose a uniform box with the full ratio. Start 24 chains uniformly, discard 180 blocks in the first run or 240 in the repeat, then save every second block for 240 blocks. Block acceptance was 66% in both. Subtract the bridge log correction from each trial log weight. [bridge.py](bridge.py) verifies the geometric-mean identity independently from the saved feature arrays.
- The [four-corner analysis](split.py) holds the original spectral shape fixed and scales its coefficients by $b/d$ because the saved features already include $d$. [coupling.py](coupling.py) and [size.py](size.py) use the same convention. Relative weight ESS excludes autocorrelation. Flag ESS below 15% or a chain above 25%. In coupling.json, the zero-strength 40 and 50 rows and the quarter-strength 50 row have low ESS. The plain four-to-eight-step table stays above 40%.
- All errors are one estimated SE. For changes we take the larger of a paired chain-deletion jackknife and the largest block error on the paired influence series through whole chains. Fit errors propagate independent cell SEs to first order. Split R̂ uses rank normalization and folding. Error bars exclude model selection, uncertainty from pilot choices, finite-chain bias and missed modes. [stress.json](stress.json) records maxima over 15 contractions on eight probes per neural density or four per plain cell at 5, including full trial, Jacobian and volume. All maxima were negative. This finite screen cannot guarantee stability.

## Regenerate in a disposable copy

These commands rewrite arrays and reports. Different floating-point libraries may change Monte Carlo trajectories. The earlier capped series must match for extend.py. The simpler replay above uses the archived series directly.

~~~bash
source env.sh
bash ../HEG2D-hierarchy/compile.sh
python draw.py
python build_neural.py
for k in 21_P_21_0_5 26_P_13_13_5; do
    python plain.py "$k"
    python plain.py "$k" --half
done
(cd ../HEG2D-repair && source env.sh && python sample26.py)
python extend.py
python analyze.py --plain --write
python analyze.py --write
python diagnostics.py --write
python pathscan.py --write
python transfer.py --write
python bridge.py --generate --write
python repeat.py --generate --write
python split.py --write
python coupling.py --write
python size.py --write
python stress.py --write
python plot.py
python scaling_plot.py
~~~
