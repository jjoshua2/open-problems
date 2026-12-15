# Charge backflow from a spin–charge decomposition

**One added layer lowered the estimated energy by 1.262 ± 0.111 µHa/electron over the [18-step charge-wave state](../HEG2D-geometry).** Both new confirmation runs favored it, with a combined change of −1.102 ± 0.248 µHa/electron. The calculation uses correlated sampling for HEG2D/square_26_P_13_13_50 at Gamma. It has no independent leaderboard score. PR #15 is a separate submission.

The strongest central estimate comes from jointly fitting 17 charge displacements and 17 amplitude coefficients. A second version uses the measured static structure factor to set the amplitudes. It retained 94% of the central gain with 17 fitted coefficients plus 17 measured inputs. This is a useful design constraint on this cell. Its transfer to other densities, sizes or reference states remains an open question.

## Wavefunctions

Use [state.py](signed/states/state.py) with the corresponding NPZ in [states](signed/states). All include the earlier state. The network weights stayed frozen. The 18 steps remain, followed by one additional coordinate map.

| Model | Starting checkpoint 310052 | Starting checkpoint 685120 |
|---|---|---|
| Joint charge fit | [both_310052.npz](signed/states/both_310052.npz) | [both_685120.npz](signed/states/both_685120.npz) |
| Structure-factor constraint | [excess_310052.npz](signed/states/excess_310052.npz) | [excess_685120.npz](signed/states/excess_685120.npz) |

The joint estimates were −0.01981289 ± 0.00000059 and −0.01981115 ± 0.00000086 Ha/electron, respectively. The first is the candidate for independent verification based on its lower central estimate. This choice is retrospective. Relative to the earlier eight-shell spin state the paired joint difference was −4.013 ± 0.156 µHa/electron over the same 12 runs.

## What the spin experiment revealed

Write the normalized charge and spin densities as C(k) and S_z(k), sums of exp(i k·x_j) weighted by 1 or ±1 and divided by sqrt(N). Here x is in fractional box coordinates and k includes 2π. The product C(q) S_z(k) S_z(l), with q+k+l=0, sums over all ordered electron indices. For its real part the contribution from triples with at least two equal indices is exactly

    ( |C(q)|² + |S_z(k)|² + |S_z(l)|² − 2 ) / sqrt(N).

Each equality gives one power. The all-equal term is counted three times and needs two subtractions. Removing this expression leaves only distinct indices. The constant drops out of the coordinate field. [distinct_signed.py](distinct_signed.py) checks the gradients against a direct sum with a distinct-index mask.

We ranked mixed triples by absolute amplitude force divided by its standard error using the earlier training moments. Among the top twelve, three share the axial charge wave (3,0) up to square symmetry. Their training responses motivated a one-coefficient displacement shared across these three orbits. We then split it into components at that same coefficient. This decomposition is exploratory. Each row measures a finite map, so the energy differences need not sum exactly.

| Mixed-spin test, 10 runs | ΔE vs 18 steps, µHa/e |
|---|---:|
| 12 amplitude and 12 displacement coefficients | −0.059 ± 0.040 |
| Shared axial displacement | −0.033 ± 0.010 |
| Repeated-index terms alone | −0.0675 ± 0.0065 |
| Charge part alone | −0.0579 ± 0.0036 |
| Spin part alone | −0.0099 ± 0.0060 |
| Distinct indices alone | +0.0323 ± 0.0079 |

All ten repeated-index estimates were negative. All ten distinct-only estimates were positive. The result concerns this specific shared field with fixed coefficients. A separately optimized distinct-index model might behave differently.

## From charge fluctuations to the amplitude

For each of 17 square-symmetry orbits with 0 < |k/(2π)|² ≤ 32, define F_m as the mean of |C(k)|² over the orbit. The new state is given by

    y = T(x) = x + sum_m p_m grad F_m(x) / |k_m|²
    psi_new(y) = psi_18(x) exp(sum_m a_m F_m(x)).

The energy was fitted with the same regularized response calculation as the earlier joint study. For each seed use normalized weights from the full 18-step transformation. Average the gradient g, Hessian H and log-weight derivative covariance V over the four training ensembles. Solve the quadratic model with Hessian H + 0.15 diag(H) + 20 V in the specified subspace. The finite map and its Jacobian are evaluated after fitting. In an orbit the directional second derivative of F_m is bounded in absolute value by |k_m|² for unit directions. This follows by averaging the squared phase differences over independent electron indices and square rotations. Thus sum |p_m| bounds the displacement Lipschitz constant. It is 0.431 for the joint fit and 0.402 for the constrained fit, giving a unique inverse.

The training data provide the static structure factor S_m = ⟨F_m⟩ under the 18-step state. For an independent complex Gaussian mode, the density of its power is proportional to exp(−F/S). Dividing by the independent uniform-particle Gaussian limit of unit variance and taking the square root suggests a log-amplitude contribution −(1/S−1)F/2. The displacement generated by a single mode changes its power to leading order by 2pF if the second harmonic is neglected. With orbit averaging, each component gets its share of p. Evaluating the original log amplitude at the inverse coordinates then induces a term of the opposite sign. Compensating it suggests

    a_m = (1 − 1/S_m) p_m.

This is a Gaussian approximation that neglects mode coupling, higher harmonics and non-Gaussian statistics. The unit term describes the independent uniform reference measure. The physical electron gas already has exchange and correlations. The relation does not follow exactly from the many-electron Schrödinger equation.

| Charge layer | Confirmation pair | All 12 runs |
|---|---:|---:|
| Single axial (3,0) displacement | −0.089 ± 0.018 | −0.100 ± 0.008 |
| Amplitudes fitted alone | −0.031 ± 0.026 | −0.015 ± 0.011 |
| Displacements fitted alone | −0.432 ± 0.115 | −0.455 ± 0.050 |
| Joint fit | −1.102 ± 0.248 | −1.262 ± 0.111 |
| Fit with a = −p | −0.647 ± 0.145 | −0.704 ± 0.056 |
| Fit with a = −p/S | −0.854 ± 0.312 | −1.015 ± 0.194 |
| Fit with a = (1−1/S)p | −0.994 ± 0.271 | −1.191 ± 0.151 |
| Replace a in the joint fit with (1−1/S)p | −1.035 ± 0.294 | −1.235 ± 0.164 |

All entries use µHa/electron against 18 steps. The 17-variable constrained fit improved on the simpler −p/S rule by 0.177 ± 0.043 and trailed the joint fit by 0.071 ± 0.040. The replacement experiment reuses jointly optimized p. Only the constrained fit solves directly with half as many variables. The structure factors are measured on training samples and are stored with the [rule coefficients](signed/structure.npz).

The coupling matters. At the joint coefficients, retaining only the displacement gave −0.069 ± 0.121 and retaining only the amplitude gave +0.760 ± 0.234. Their paired interaction E(both) − E(displacement) − E(amplitude) + E(base) was −1.953 ± 0.008. These controls hold the coefficients fixed. Separately refitting each part gives the first two multivariable controls in the table.

## Evidence and limits

- The four training seeds 642817–642820 and earlier triad ranking were separate from every reported evaluation. The initial spin test used seeds 643271–643272 plus eight archived evaluation seeds. We inspected early results before designing the decomposition and charge follow-up. Those ten runs are exploratory for the charge comparison.
- The final two seeds 643391–643392 were generated for the charge follow-up. The charge fits and structure-factor rules were fixed before scoring them. The 34-coefficient joint model is the main charge comparison. The other controls and rules are exploratory. The 12 runs comprise 115,200 retained points across 288 chains, with 1,000 discarded blocks and a stride of three. They target the frozen full-amplitude reference. The new wavefunctions are evaluated by reweighting and the integration-by-parts estimator used previously.
- Each seed has 24 chains of 400 points. Uncertainties use the maximum of chain jackknife, influence and block standard errors at lengths 20, 50, 100 and 200. Within each starting checkpoint and then across the two checkpoints we take the larger of propagated and empirical standard errors. No correction is made for model selection, multiplicity or common sampling bias.
- All 12 joint differences ranged from −1.689 to −0.854. All 24 half-run differences and all leave-one-chain estimates favored the joint state. Minimum importance weight overlap was 0.9255. Maximum rank-normalized folded split R-hat was 1.0131 for log weights and 1.0050 for the paired influence. These diagnostics cannot establish complete mixing or rule out systematic error.
- [Checks](signed/states/checks.json) cover all fourteen exports. They compare forward maps to JAX, signs and log amplitudes under exchange, wrapping, translation and axis swap on eight configurations per checkpoint, plus a gradient and kinetic comparison on one configuration per checkpoint. The largest log-amplitude discrepancy was below 1.3e−12, fractional-coordinate gradient error below 6e−12 and kinetic difference below 5e−17 Ha/e. These are numerical consistency tests.

## Reproduction

With NumPy, SciPy and the adjacent earlier packages present, run from this directory to verify the [summary](signed/summary.json), training fits, exports and recorded trajectories by checksum.

```sh
sha256sum -c SHA256SUMS
python verify_power.py
python replay_signed.py
```

For full regeneration, use a disposable copy of the neural directory with HEG2D-triads, HEG2D-wave-backflow, HEG2D-joint-wave, HEG2D-geometry and finally this package overlaid in order. Use the Python environment described in the earlier studies. The included raw data suffice. To resample the four new runs, execute sample_signed.py before prep_signed.py in that copy and remove the old signed/summary.json before writing a replacement. Use Linux with fork-based process pools.

```sh
source ./env.sh
g++ -O3 -ffast-math -march=native -shared -fPIC orbit_hessian.cpp -o flow/orbit.so
g++ -O3 -ffast-math -march=native -shared -fPIC trace_gradient.cpp -o geometry/trace.so
g++ -O3 -ffast-math -march=native -shared -fPIC spin_hessian.cpp -o signed/spin.so
python prepare_flow.py
python prepare_flow.py new
python prep_combined.py
python prep_geometry.py
python prep_signed.py
python bridge_signed.py
python cache_signed.py all
python fit_signed.py
python choose_signed.py
python eval_signed.py all
python distinct_signed.py
python fit_power.py
python choose_power.py
python eval_power.py all
python structure_power.py
python eval_structure.py
python export_power.py
python check_power.py
python verify_power.py
python replay_signed.py
```

New code is Apache-2.0 and builds on the earlier HEG2D studies.
