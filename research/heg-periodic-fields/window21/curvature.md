# A training penalty for the energy of close pairs

[Reservation](https://github.com/jjoshua2/open-problems/blob/6a55772e3999140f6bb00773c007b580dcdc405a/claims/X-heg-window21.md) · [holdout plan](https://github.com/jjoshua2/open-problems/blob/75800e0904bc8c374a4cf8ad43a5f3d9971d6790/claims/X-heg-window21.md) · [penalty](pairwall.py) · [matched fits](curvature21.py) · [derivative checks](data/curvatureCheck.json)

## Why change training?

The extra short splines improve the signed estimate but concentrate fluctuations on close pairs. Matching the contact slope and limiting the change of log amplitude did not prevent these fluctuations. A log-amplitude wall limits a value. The kinetic energy is sensitive to a second derivative. Try to reduce the latter directly on synthetic examples while still training the variational energy on sampled configurations.

## Derivation in any dimension

Let $X=R/r_s$ and hold the center $c=(X_i+X_j)/2$ fixed. For $r=X_i-X_j$,

$$\Delta_i+\Delta_j=\tfrac12\Delta_c+2\Delta_r,\qquad T_r=-\frac{10^6}{Nr_s^2}\frac{\Delta_r\psi}{\psi}.$$

Energy units are µHa/e. At a fixed configuration with nonzero wavefunction let $O_a=\partial_a\log|\psi|$. The pair-relative contribution to the local energy derivative is
$$\partial_a T_r=-\frac{10^6}{Nr_s^2}\big(\Delta_r O_a+2\nabla_r\log|\psi|\cdot\nabla_r O_a\big).$$
Differentiate the discrete relative-coordinate kinetic estimator directly. With $X^\pm$ denoting shifts of the two particles by opposite half steps along a coordinate,
$$J_a=-\frac{10^6}{Nr_s^2 h^2}
\sum_{\nu,\pm}\frac{\psi(X^\pm)}{\psi(X)}\left[O_a(X^\pm)-O_a(X)\right].$$
Use **signed** ratios even if the stencil crosses a zero. This expression is exact for the discrete estimator where the derivatives exist and second-order accurate for the continuum derivative on smooth neighborhoods. It uses $2d$ shifted first-parameter derivatives instead of a full mixed Laplacian. Hold the pair choice fixed. In training $h=.004$ in scaled units, so the bohr shifts of each particle are $\pm .06$ at $r_s=30$.

Only the relative kinetic term is differentiated. The residual $e$ is the **full** local energy on each compressed example minus that iteration's median energy on the current training walkers. All other terms in the residual are held fixed in this model. Compression uses exactly the same 64 training examples per iteration as the original .3 amplitude wall, moving the nearest pair toward a uniform target in [.1,.8] without increasing its separation.

For each example store $\sqrt{w}J/250$ and $\sqrt{w}e/250$ with
$$ w=\left[1+(e/750)^2+\left(\frac{|\nabla_X\log|\psi||^2}{100N}\right)^2\right]^{-1}.$$
Take the five most recent sets of examples and carry the linear prediction from their original coefficients $\theta_i$ to the new iterate. The additional objective, in µHa/e, is
$$\frac{.25}{m}\sum_{i=1}^m w_i\left[\frac{e_i+J_i(\theta+\delta-\theta_i)}{250}\right]^2.$$
Freeze $w_i$ within this update. Stack the weighted rows after dividing by the trainer's column scales to form $R$, and denote the current prediction at zero step by $b$. The trainer minimizes a quadratic $v^TMv-2f^Tv$ in scaled parameters and total Hartree. Add $a R^T R$ to $M$ and subtract $a R^T b$ from $f$, where $a=.25 N\,10^{-6}/m$. This positive semidefinite contribution is a heuristic. No variational inequality or exact full-energy Jacobian is claimed. No measurement uses the compressed examples, the penalty, a clipped energy or a changed evaluator.

## Checks and exclusions

On $\psi=r_x\exp(\lambda |r|^2)$ the exact Laplacian ratio is $2\lambda(d+2)+4\lambda^2|r|^2$. Seven pairs per dimension include a sign-changing stencil. In 2D and 3D the largest relative error of the parameter derivative was below 9e−6 at .004 and dropped by a factor of four at .002. Symmetric parameter perturbations on twelve real compressed inputs gave relative vector errors 9.98e−7 and 5.99e−6 in the original and extended bases. Tests include conservation of the pair center, the sign of the linear term, a directional quadratic check, and an exact no-op at zero strength.

[Original-range refit](data/starCoarsetrain.json) and [extended-range refit](data/starFinetrain.json) each used 2,048 walkers, 60 Newton updates, initial burn 100, gradient guide .5, wall .3, fast .15 and clip .2. Starting archives and trainer hashes match restrained and regular, respectively. The new seeds were 21990701 and 21990702. Both finished. Combined cost was 1,182 s wall and 1.01 core hours, 741,920 KiB peak. Every fit is conditional on the single initial rounds fit.

The coarse pilot passed the final finite-difference test but missed the fixed .0001 µHa/e kinetic threshold on both the [log Hessian](data/starCoarsejax.json) (.00803) and [shifted contraction](data/starCoarsepole.json) (.000292). The latter's amplitude ratio at pilot 8 was .9999999957 at kinetic −55,336. Even a small denominator error matters there. Exclude it. **The intended equal-penalty comparison is unavailable.** An earlier original-range control and the frozen four-shell entry are available. Their comparisons confound range with regularization and training noise.

The extended refit passed the [pilot](data/starFinejax.json) at 1.51e−6 and the [shifted check](data/starFinepole.json) at 5.06e−7. In the separate build audit both refits agreed on all 64 signs, relative log amplitudes and gradients, but missed .01 µHa/e on artificial inputs. The largest native discrepancies were [.0465](data/starCoarsebuild.json) and [.9065](data/starFinebuild.json), the latter on a squeezed start. All 16 sampled points per model agreed to 3e−9. The [direct extreme check](extremes21.py) then tested 32 largest deviations, 16 largest gradients and 16 closest pairs in each original screen. The [starFine](data/starFineextreme.json) and [star](data/starextreme.json) banks supplied 57 and 60 distinct rows. No sign differences. The worst kinetic errors were 2.99e−7 and 2.17e−6 µHa/e. This does not resolve arbitrary clustered configurations.

## Screening results

Use first minus second in µHa/e. The common new draw is [starFinedraw0](data/starFinedraw0.json), seed 21990810. The signed correction uses Hermiticity as in [angle.md](angle.md). All comparisons here are correlated.

| Control minus starFine | Separate chains | Raw bridge | Signed | Uniform signed | Grid signed |
|---|---:|---:|---:|---:|---:|
| [star](data/curve0starts.json) | −.072 ± .262 | .451 ± .118 | .298 ± .028 | .311 ± .051 | .286 ± .024 |
| [restrained](data/curveOld0starts.json) | .187 ± .220 | .379 ± .099 | .265 ± .011 | .270 ± .014 | .261 ± .018 |

The [65,536-draw tail diagnostic](data/starFinedraw0tail.json) found Hill 3.095. Of the 65 largest deviations, 32 involved a distance below .6. These contributed 5.02% of local-energy variance. The variance was 631 (µHa/e)² versus 1,750 for star on its earlier screen. No tail fit proves finite variance. The angle estimator was −1.96 ± 2.23 on this comparison and is uninformative.

## Frozen holdout

[Fresh comparisons](data/curvestarts.json) used independent seeds for all four banks. Each contains 64 chains with 2,048 warmup and 2,048 retained configurations, half from each start type. Raw bridge precedes the signed estimate. Each uncertainty uses whole-chain deletion and recomputes normalization, including on each start stratum. The ordinary and guided replicates have equal weight.

| star minus starFine | Separate chains | Raw bridge | Signed |
|---|---:|---:|---:|
| [Ordinary](data/curve4angle.json) | −.036 ± .154 | .275 ± .065 | .295 ± .013 |
| [Gradient guide](data/curve5angle.json) | .293 ± .149 | .225 ± .067 | .279 ± .005 |
| Both | .128 ± .107 | .250 ± .047 | .2870 ± .0070 |
| Uniform starts | .114 ± .146 | .195 ± .060 | .2831 ± .0079 |
| Perturbed grid starts | .143 ± .159 | .305 ± .072 | .2910 ± .0115 |

The [independent reduction](data/audit-curvature.json) gives signed largest block error .00710, integrated lag error .00713 and maximum single chain deletion shift .00399. The signed time-half difference was .0252 ± .0139. The ordinary and guided gains differed by .0155 ± .0139. Influence IAT was 1.13 to 2.36, minimum bridge ESS fraction .968, largest normalized weight 1.86, and signed overlap .999934. Despite these reassuring weight diagnostics, one point carried **56.7% of the two-law variance of the ordinary signed influence** (74.2% within its bank). The corresponding maximum in the guided comparison was 6.55%. Keep all points. Treat the last digit of the signed estimate cautiously. The raw bridge, guided estimate and separate starts support the direction. The raw gain decomposes into a kinetic saving .585 ± .040 and potential cost .335 ± .039. This decomposition is for the raw estimate. The signed correction cannot simply be allocated to those two terms.

The [new state](data/starFine.npz) gave direct −32062.856 ± .090 and guided −32063.098 ± .082. The direct minus guided difference .242 ± .121 merits another independent check. Kinetic minus gradient form was 5.21 ± 7.70 and 4.48 ± 7.90 respectively. At simple real nodes the direct kinetic balance can have divergent variance. The [two direct panels](data/starFinedraw4tail.json) gave Hill 2.305 and 2.698, with 25 and 28 close pairs in their 65 worst deviations. The [per-attempt ledger](measurements.md) links to actual energy variances, diagnostics, timing, weight tails and autocorrelation. This test is strong evidence for a paired gain in the fixed 21P square at 30, with no standalone precision claim at the .007 level.

## Reproduce the refit and the holdout

Begin with the [base replay](replay.md), from a fresh location with the restrained and regular starting archives, strict native build and pilot1. Restore checkpoints and draw cards together with matching banks. Use a private index export with research commit c33ce403b20e71c6776f03eab727efa4cd9f1f0a, JAX 0.8.3 x64, nice 19, four physical cores, no GPU. Keep the native memory limit local to each subshell.

```bash
(
  source flex24/env.sh
  export PYTHONPATH=range12:$PYTHONPATH
  run_heg window21/curvature21.py test
  run_heg window21/curvature21.py train starCoarse starFine
  run_heg window21/precision21.py prepare starCoarse starFine
)
export JAX_ENABLE_X64=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
unset OMP_PLACES OMP_PROC_BIND PYTHONPATH
export HEG_REPLAY_REV=c33ce403b20e71c6776f03eab727efa4cd9f1f0a
for k in starCoarse starFine; do
  bash window21/verify.sh "$k" point 11 || test -s "window21/data/${k}jax.json"
  python3 -B window21/guard.py "work/window21/${k}pole.resources" "$VPY" -B -u window21/pole21.py work/window21/rounds/state.py "$k" || test -s "window21/data/${k}pole.json"
done
python3 -B window21/guard.py work/window21/curvbuild.resources "$VPY" -B -u window21/precision21.py compare starCoarse starFine
(
  unset OMP_THREAD_LIMIT
  source flex24/env.sh
  export PYTHONPATH=range12:$PYTHONPATH
  run_heg window21/curvature21.py 0 starFine
  run_heg window21/angle21.py star starFine stardraw0 starFinedraw0 curve0
  run_heg window21/starts21.py curve0 curve0
  run_heg window21/angle21.py restrained starFine restraineddraw0 starFinedraw0 curveOld0
  run_heg window21/starts21.py curveOld0 curveOld0
)
python3 -B window21/guard.py work/window21/curveextreme.resources "$VPY" -B -u window21/extremes21.py starFine star
(
  unset OMP_THREAD_LIMIT
  source flex24/env.sh
  export PYTHONPATH=range12:$PYTHONPATH
  for r in 4 5; do
    run_heg window21/extend.py test star --reps "$r"
    run_heg window21/curvature21.py "$r" starFine
    run_heg window21/angle21.py star starFine "stardraw$r" "starFinedraw$r" "curve$r"
  done
  run_heg window21/starts21.py curve curve4 curve5
)
python3 -B -c 'import sys,json;sys.path.insert(0,"window21");from reduce21 import report;print(json.dumps(report("curve",[4,5])[0],indent=1))'
```

## Full research verifier

For an independent score use [the frozen checkpoint](https://github.com/jjoshua2/open-problems/blob/8bdda9f3a54915ee26f26f9eafd639a65537615a/research/heg-periodic-fields/window21/data/starFine.npz) with SHA-256 `193d1f0d387e5b1ba73b937079a018dc884f03dfda02180802d457b30d2b4125` and [original evaluator](https://github.com/jjoshua2/open-problems/blob/feb32fbdaeeee386b8d81034cb35e77aefdba446/qmbl-gas-rounds/state.py). This step needs no training banks. From the research root after bootstrap prepare and restoring the three input files, in a fresh pinned CPU shell outside the native memory limit, run the following with the private scorer export. The pair is self-contained apart from that export and the pinned CPU environment.

```bash
test -d "$INDEX"
test "$(cat "$INDEX/verifier/REVISION")" = c33ce403b20e71c6776f03eab727efa4cd9f1f0a
D=$(mktemp -d /tmp/heg-pair-starFine.XXXXXXXX)
echo "$D"
mkdir -p "$D"/window21/data "$D"/work/window21/rounds
cp -p window21/{verify.sh,receipt.py,guard.py} "$D/window21/"
cp -p window21/data/{starFine.npz,starFineref.npz,instance30.json} "$D/window21/data/"
cp -p work/window21/rounds/state.py "$D/work/window21/rounds/"
cd "$D"
sha256sum window21/{verify.sh,receipt.py,guard.py} window21/data/* work/window21/rounds/state.py > snapshot.sha256
test "$(sha256sum window21/data/starFine.npz|cut -d' ' -f1)" = 193d1f0d387e5b1ba73b937079a018dc884f03dfda02180802d457b30d2b4125
test "$(sha256sum work/window21/rounds/state.py|cut -d' ' -f1)" = 8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c
HEG_REPLAY_REV=c33ce403b20e71c6776f03eab727efa4cd9f1f0a JOBS=3 HOURS=5 CHUNK=2 bash window21/verify.sh starFine pair 9122951 9122952
sha256sum -c snapshot.sha256
python3 -B window21/receipt.py starFine 9122951 9122952
```

## Independent measurement

The [pair](data/pairstarFine/summary.json) passed at **−32063.105 ± .105 µHa/e** with sampler agreement .673 SE. The [entry check](data/pairstarFine/entry.json) compared 19 log amplitudes to within 2.07e−10 with the same signs. The [plan](data/pairstarFine/plan.json), [input hashes](data/pairstarFine/input.sha256) and [timing and card hashes](data/pairstarFine/audit.json) are from the private copy. To match the historical wrapper hashes, take the three scripts from 8bdda9f3a54915ee26f26f9eafd639a65537615a. The index snapshot was 84e6ac9a942531b7547545873a3bfbc7106821e5. The packaged JAX evaluator used three workers, chunk size two, x64 on CPU. The pair took 5,655 s and 4.71 core-hours with peak session RSS 2.27 GB.

Each sampler retained 128 chains × 512 draws after burn-in, 21 moves per draw. The energy units are µHa/e, variance in squared units. The larger of blocking, autocorrelation and chain-mean errors was the chain error in both cases. The last two diagnostics before the wall time are the disagreement between the first and last halves and the kinetic consistency test in standard errors.

| Moves and kinetic | Seed | Burn | Energy ± SE | Variance | Bulk / tail ESS | IAT | Hill | Max R-hat | Halves | Kinetic | Wall s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [All, AD](data/pairstarFine/first.json) | 9122951 | 2000 | −32063.180 ± .153 | 653.54 | 37202 / 42906 | 1.67 | 2.55 | 1.0095 | 2.09 | 1.41 | 3213 |
| [One, FD](data/pairstarFine/second.json) | 9122952 | 42000 | −32063.038 ± .145 | 678.92 | 30429 / 37377 | 1.93 | 2.68 | 1.0112 | .68 | .34 | 2153 |

Both have tail warnings. The second has an R-hat warning on log amplitude. The largest retained draw contributes 1.29% and 4.80% of energy variance respectively. Neither SE was marked unreliable. No reported nonfinite fields, skipped kernel checks, burn caps or HEG advisories. The kinetic path discrepancies were 8.45e−8 and 4.57e−8. The inverse-variance result is consistent with the guided bank. Subtracting the older star research pair gives .537 ± .169 saved, but the scorer revisions differ. Use the held-out same-code bridges above for a comparison. The new score is research evidence only.

## Crowded starts at the next pin

Research 2.10.0 appeared while this pair was running. The pair kept its old scorer. A new private export at index 4bce73001984bd2b415aac4392d98d21a3822919 supplied the standalone check below. Run from the same CPU environment, with four cores pinned at nice 19, one job at a time, in a fresh directory with inputs prepared as in [replay](replay.md). The guard records process time including launch, the diagnostic card times the squeezed walks separately.

```bash
set -euo pipefail
export JAX_ENABLE_X64=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
unset OMP_PLACES OMP_PROC_BIND PYTHONPATH
"$VPY" -B "$INDEX/verify.py" --pins
test "$(cat "$INDEX/verifier/REVISION")" = 248067cfa4da20afa2d92c50c1670c1254aa2b9b
for spec in 'starFine 9122971' 'star 9122972';do
 read -r k seed <<< "$spec"
 card="$PWD/window21/data/${k}crowding210.json"
 test ! -e "$card"
 python3 -B window21/guard.py "work/window21/${k}crowding210.resources" "$VPY" -B -u "$INDEX/verify.py" heg-crowding \
  --instance-file "$PWD/window21/data/instance30.json" --state "jax:$PWD/work/window21/rounds/state.py:build" \
  --params "$PWD/window21/data/$k.npz" --moves 4000 --seed "$seed" --out "$card" || test -s "$card"
done
```

Both checkpoints were **clear** on the first 4,000 moves. Each used 128 uniform chains and then 128 squeezed starts, with cluster sizes 4, 6, 9, 13, 17 and 21 at compression factors .60, .40, .25 and .12. Each had 128 dissolved clusters, zero borderline, zero hidden and zero uniform chains apart. The [starFine card](data/starFinecrowding210.json) records a late uniform drift of −1.68 in log amplitude, the [star card](data/starcrowding210.json) −1.32. Total elapsed times were 304 and 228 s respectively. This checks escape under the specific stress test. It leaves the separate kinetic stress failures in place and does not upgrade either older pair to a 2.10.0 measurement.

## What is the remaining Fourier slope worth?

The two starFine scorecards have test-chain energy slopes of +1.76 ± .33 and +1.75 ± .36 for charge band 8, −2.61 ± .25 and −2.70 ± .34 for band 9, +1.99 ± .31 and +2.34 ± .31 for band 10. These are µHa/e per training standard deviation of log amplitude, measured on 64 held-out chains for each move type. The [earlier star pair](data/pairstar) has the same signs. Define $B_j$ as the average of $|\rho_h|^2/N$ with radial weights $[1-2||h|-j|]_+$ on the square grid, $|h|>6$. All relevant waves fall inside the probe's box. Measure the cost of the unstandardized contrast $F=B_9-(B_8+B_{10})/2$. This is an exploratory diagnostic chosen after reading the cards. No further training.

For a real trial with nodes held fixed, integration by parts with periodic boundaries gives the energy of $\exp(aF)\psi$ under parent draws. With $X=R/r_s$ and local energy $E_L$ in µHa/e,
$$
E(a)=\frac{\langle e^{2aF}(E_L+a^2P)\rangle}{\langle e^{2aF}\rangle},\qquad
P=\frac{10^6}{2Nr_s^2}\sum_i|\nabla_{X_i}F|^2.
$$
Inverse guide weights go in both sums. For a single wave $q=2\pi h/L$, $\nabla_i |\rho_h|^2/N=-2q\,\mathrm{Im}(e^{iqX_i}\rho_h^*)/N$. Form the weighted vector sum **before** squaring. The [implementation](pricebands.py) matched the 2.10.0 band probe to 3.8e−15 on seven points and all coordinate differences to 8.6e−10. It also checks zero net gradient.

The [two archived banks](data/bandPrice.json) have 64 × 2048 draws each after 2048 burn, seeds 21990814 and 21990815. Average the ordinary and guide estimates equally. The initial saving slope $-2\,\mathrm{Cov}(F,E_L)$ was .981 ± .032 and mean $P$ was 179.66 ± .10. A large slope in standard errors can buy very little. Ignoring curvature of the reweighted local energy predicts a scale $.981/(2\times179.66)=.00273$ for the coefficient. The table instead uses the full finite ratio.

| Coefficient | Mean kinetic cost at the tilt | Saving ± chain SE | Largest block SE |
|---:|---:|---:|---:|
| .0015 | .000404 | .001067 ± .000047 | .000049 |
| .0030 | .001617 | .001325 ± .000095 | .000099 |
| .0060 | .006469 | −.000585 ± .000190 | .000197 |

At .0030 the two banks gave .001524 ± .000135 and .001126 ± .000134. The discrepancy is 2.1 SE. The importance ESS fractions are 1.000 and .968, maximum relative weights 1.009 and 1.80, IAT 1.67 and 1.63. The start and time differences are below 1.1 SE combined. The estimate is far below the .03 target and lacks a fresh target-chain confirmation. Drop this fixed contrast from the shortlist. A change to the charge fields inside the backflow remains open.

For a transfer to another 2D square hold $qr_s=2\sqrt{\pi/N}\,|h|$ fixed. This means rescaling both the center and the half-width of each hat by $\sqrt{N/21}$ and rebuilding the full reciprocal set. For a different cell shape use actual reciprocal lengths. This is a proposed prescription, untested here.

Reproduce on the two matching scratch banks with the 2.10.0 export. Elapsed time was 42 s, single CPU, peak 324032 KiB.

```bash
(
  source flex24/env.sh
  export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 PYTHONPATH=range12:$PYTHONPATH
  unset OMP_PLACES OMP_PROC_BIND
  nice -n 19 taskset -c 16 python3 -B -u window21/pricebands.py "$INDEX"
)
```
