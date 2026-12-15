# Charge-wave backflow for HEG2D, 26 electrons at r_s = 50

**Twelve coordinate coefficients lowered the energy estimate by 0.656 ± 0.131 µHa per electron on top of the previous full amplitude model.** The square cell has 13 electrons of each spin at Gamma. The neural network, spin map and amplitude weights were frozen. This is a research result. PR #15 used an earlier wavefunction and was not the comparator. No leaderboard verifier has scored these four new checkpoints in this experiment.

## Results

Entries are first minus second in µHa/e with estimated standard errors. Negative favors the first state.

| Change | Archived evaluation | Fresh evaluation | Pooled |
|---|---:|---:|---:|
| Twelve coefficients minus amplitude baseline | −0.580 ± 0.184 | −0.732 ± 0.159 | −0.656 ± 0.131 |
| Shared coefficient minus amplitude baseline | −0.175 ± 0.154 | −0.407 ± 0.150 | −0.291 ± 0.152 |
| Twelve coefficients minus shared coefficient | −0.405 ± 0.101 | −0.325 ± 0.105 | −0.365 ± 0.073 |
| Amplitude baseline minus earlier spin-response model | −1.534 ± 0.201 | −1.429 ± 0.180 | −1.482 ± 0.190 |
| Twelve coefficients minus earlier spin-response model | −2.114 ± 0.385 | −2.160 ± 0.263 | −2.137 ± 0.322 |

Each contrast uses the same sample points for the two states. The last comparison reweights the earlier spin-response wavefunction directly. Its uncertainty includes covariance. The absolute estimates for the full model differ between the archived and fresh cohorts by about 2.94 µHa/e. Paired changes are more precise. The two starting checkpoints gave pooled absolute estimates of −0.01981052 ± 0.00000107 and −0.01980886 ± 0.00000215 Ha/e. The evidence does not reliably rank the two starts.

## What changed

For fractional physical coordinates x, use the normalized charge mode R(k) = sum_j exp(2 pi i k·x_j)/sqrt(26). Each F_m is the square-symmetry average of Re[R(k)R(l)R(−k−l)]. The chosen twelve orbits come from the previous amplitude-only screen, with indices 46, 106, 114, 120, 164, 166, 231, 264, 268, 420, 432 and 527 in the previous archive's terms.json.

For each orbit, put B_m = sqrt(26) times the sum of the three squared angular wave numbers divided by two. Starting at x, apply this update twelve times with the same weights.

    x_next = x + sum_m p_m grad F_m(x) / (12 B_m)

The new wavefunction at the final point equals the original amplitude baseline at x. Backflow thus moves the entire wavefunction including its sign structure. The shared arm has one adjustable scalar multiplying the three normalized gradients for indices 46, 106 and 164. These combine a box-scale mode with two shorter waves. It tests a simpler restricted family. The full arm also contains nine other orbits, so the gap cannot be attributed solely to untying coefficients.

The spectral norm of each F_m Hessian is at most B_m. Expand the product as a sum over three independently uniform electron indices. For a unit direction in configuration space, the absolute second derivative is bounded by 26^(3/2) times the expected square of the sum of the three selected directional projections. The mean cancels by momentum conservation. Independence leaves the sum of the three variances, bounded by the corresponding raw second moments. Averaging over square symmetry turns each wave-vector outer product into half its squared norm times the identity. This yields B_m. The per-step displacement therefore has Lipschitz bound sum(abs(p))/12, at most 0.478 here. Each step has a unique inverse on the periodic cell.

## Training and measurement

The fit used the original full-amplitude samples 642817–642820 only. These four archived seeds exhibited slow spin mixing in the previous experiment. The full model uses a regularized quadratic response computed for one infinitesimal displacement. It solves (H + 0.15 diag(H) + 20 Cov) p = −g in microhartrees per electron, where Cov is the covariance of the first log-weight derivatives. The shared arm solves the same equation restricted to one direction. The twelve-step implementation preserves the first-order response. All comparisons use the finite composed map and do not rely on its quadratic prediction.

Archived evaluation used seeds 642831 and 642832. Fresh evaluation used 642891 and 642892. Neither evaluation cohort entered the fit. The new chains were generated concurrently with fitting, using the previously frozen full-amplitude baseline. Candidate contrasts were computed after both parameter vectors were fixed. Each cohort includes one seed per checkpoint, 24 chains per seed and 400 retained configurations per chain. The sampling protocol discarded 1,000 blocks, then kept every third block. Each block proposes five Gaussian steps, eight opposite-spin exchanges and five Gaussian steps under the spin reference, then uses an outer Metropolis decision to target the baseline.

For the composed map T, use the weight det DT. Let u be the baseline log-amplitude gradient in physical box coordinates, and v the integration-by-parts direction from prepare_flow.py. If A is the original spin map Jacobian, h is the gradient before adding the prior triad amplitudes, and b is the prior amplitude correction gradient, then u = A^(−T)(h+b) and v = A h. The energy change added to the baseline integrated estimator is

    V(Tx) − V(x) + ( |DT^(−T)u|² − |u|² − v·grad log det DT ) / (2 N L²)

Here L = 50 sqrt(26 pi), and V is potential per electron. composite.py transports u as a covector and v as a vector at each step. Each arm is normalized by its own weight sum. The full model's relative weight overlap exceeded 0.991 in every evaluation seed. Overlap measures concentration of the weights and does not correct autocorrelation. Maximum split rank-normalized R-hat was below 1.009 across energy, lowest spin and charge powers and the log-weight correction. The twelve-term gain survived halving each run and omitting any one chain.

Errors use the maximum of the chain influence estimate, chain jackknife and block estimates for 20, 50, 100 or 200 observations. For pooled values, combine seeds within each checkpoint, then combine the two checkpoints equally. At each stage take the larger of propagated uncertainty and empirical standard error. These errors do not cover systematic bias or transfer to other sizes and densities.

## Nodal and numerical checks

For each fresh seed, rotate the closest pair of up spins through half a turn on 64 sampled configurations. Bisection finds a sign change along each path. Transform the estimated old zero using the learned map and evaluate both states at the midpoint between the old and displaced points. The signs disagreed in 128 of 128 deliberately selected probes. This establishes that the two sign functions differ. It is neither a typical sign-change rate nor a partition of the energy gain into amplitude and nodal contributions.

The standalone JAX adapter uses fixed-point inversion and implicit derivatives. The forward map, directional log determinant, exchange, wrapping, translation, reflection and amplitude checks are recorded in flow/parity.json. The kinetic energy from the inverse adapter agreed with a separate forward chain-rule calculation within 1e−16 Ha/e on 24 configurations. See flow/kinetic.json. This is an implementation check using the same baseline wavefunction.

## Replay and handoff

Use the new **flow/states/state.py** with **flow/states/full_310052.npz** or **full_685120.npz**. The shared files are controls. Enable JAX double precision. The build(instance) function accepts the original instance dictionary and returns an evaluator on weights and batches of physical coordinates. The earlier state.py does not apply the new flow.

The following steps work in this unpacked folder without a checkout. The first two Python scripts use NumPy and SciPy. The last also requires CPU JAX.

```sh
sha256sum -c SHA256SUMS
python choose_flow.py
python replay_flow.py
JAX_ENABLE_X64=1 python independent_probe.py
```

For full recomputation overlay the previous HEG2D-triads.zip and then this archive on a disposable copy of [the earlier research tree](https://github.com/jjoshua2/open-problems/tree/5156fcc99c55a73605f0ea5ea6c4143069ee5775/research/heg2d-rs50/neural). This restores the original samplers, geometry modules, base weights and training trajectories. Use the Python environment documented in the earlier archive. New runs on different computers may not reproduce bitwise results.

```sh
source ./env.sh
g++ -O3 -march=native -ffast-math -shared -fPIC orbit_hessian.cpp -o flow/orbit.so
python prepare_flow.py
python prepare_flow.py new
python flow_fit.py run
python choose_flow.py
python composite.py
python flow_bridge.py
python replay_flow.py
python flow_export.py
python flow_check.py
python kinetic_check.py
python node_probe.py
```

To draw replacement samples in a separate disposable copy, run fresh_flow.py before preparing the new inputs. Remove the old summary from that copy before recording a new result. The main archive includes the fresh and archived evaluation trajectories. The prior archive supplies the four training trajectories. New code is Apache-2.0 and extends the previous research implementation.
