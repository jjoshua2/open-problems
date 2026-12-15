# Joint charge amplitude and backflow in the 26-electron square cell

The strongest effect came from fitting the amplitude for the displaced coordinates. With the [previous twelve-coefficient displacement](../HEG2D-wave-backflow) held fixed, fitting twelve charge amplitudes lowered the estimated energy by **0.343 ± 0.029 µHa/e**. The same amplitude coefficients raised the energy by **0.182 ± 0.027 µHa/e** when the displacement was removed. This controlled change of sign is evidence that the two corrections work together.

All states target HEG2D/square_26_P_13_13_50. The neural network, prior 553-term correction and earlier spin map stay frozen. This is an entrant research experiment on two starting states. No independent leaderboard verifier has scored these checkpoints. The reference in PR #15 differs from every baseline below.

## Paired comparisons

Values give the first energy minus the second in microhartrees per electron. Lower is better. Errors are estimated standard errors. The fresh column is the primary check. The archive provides a retrospective comparison.

| Comparison | Fresh | Archived | Pooled |
|---|---:|---:|---:|
| Amplitude fitted alone versus base | −0.009 ± 0.016 | +0.001 ± 0.011 | −0.002 ± 0.009 |
| Independent fits combined versus previous | −0.137 ± 0.017 | −0.124 ± 0.012 | −0.129 ± 0.010 |
| Amplitude conditioned on fixed backflow versus previous | −0.339 ± 0.052 | −0.344 ± 0.035 | −0.343 ± 0.029 |
| Joint fit versus previous | −0.374 ± 0.065 | −0.376 ± 0.042 | −0.375 ± 0.035 |
| Joint fit versus conditional amplitude | −0.034 ± 0.025 | −0.032 ± 0.023 | −0.033 ± 0.017 |
| Joint fit versus base | −1.087 ± 0.200 | −1.032 ± 0.139 | −1.050 ± 0.112 |
| Joint fit versus eight-shell spin response | −2.266 ± 0.263 | −2.513 ± 0.330 | −2.431 ± 0.244 |

The joint fit has the lowest central estimate, but its incremental benefit over the conditional amplitude is uncertain. The full interaction contrast for the fixed displacement is −0.525 ± 0.011 µHa/e pooled. This is a difference of differences measured directly on the same configurations. It compares adding the same conditional amplitude with and without the backflow. It is not an extra gain to add to the table. The conditional correction preserves the previous nodes, so an improvement here is possible without changing the nodal surface again.

[All paired results, half-run and leave-one-chain checks](combined/summary.json) include the arm definitions below.

- **base** uses the [full amplitude state](../HEG2D-triads) before the twelve-term backflow.
- **previous** adds the previously frozen twelve-term charge displacement.
- **amplitude** fits twelve extra amplitude terms on the base.
- **separate** adds the amplitude-only fit to the previous displacement.
- **conditional** fits the amplitudes while keeping that displacement fixed.
- **joint** optimizes both sets of twelve variables together.
- **conditional_alone** and **joint_alone** remove displacement from the corresponding fitted states, preserving their amplitudes.
- **spin8** precedes both the 553-term amplitude and the twelve-term backflow.

## Method

Let x be fractional coordinates after the earlier spin map. F contains the same twelve square-symmetrized charge triples used in the displacement. The previous 553-term correction is evaluated before the spin map. The new correction is evaluated after that map. With T_p the twelve-step transformation defined in [wave backflow](../HEG2D-wave-backflow), the new trial state is

    psi_new(T_p(x)) = psi_base(x) exp(F(x) a).

With B the Jacobian of T_p, u and v the baseline vectors from prepare_flow.py and b = grad(F a), the log weight and correction to the original integrated estimator are

    log w = 2 F a + log det B
    delta E = V(T_p x) − V(x)
              + (|B^−T (u+b)|² − |u|² − 2 v·b − v·grad log det B) / (2 N L²).

The estimator follows by changing variables and integrating by parts, with potential in Ha/e and L = 50 sqrt(26 pi). The fit uses the local quadratic response at zero for one displacement, including amplitude–displacement cross derivatives. The normalized energy is regularized with 0.15 times its diagonal curvature and 20 times the log-weight derivative covariance in µHa/e. The unrestricted joint displacement had L1 norm 8.624. We constrained it to 5.75 so the same twelve inverse steps remain contractive with a per-step bound below 0.48. All reported comparisons use the exact finite twelve-step transformation. The conditional solution minimizes the same quadratic model with p fixed to the previous vector.

## Evaluation and limits

Training used four earlier reference seeds 642817–642820, which had slow spin mixing. Recovered displacement-only response blocks matched the earlier fit. All candidates were frozen before calculating evaluation contrasts. Fresh seeds 643021 and 643022 were drawn concurrently with fitting from the frozen base, using the previously developed sampler with eight opposite-spin exchanges in each block. Each seed has 24 chains, 1,000 discarded blocks, then 400 samples per chain at stride three. The archived comparison uses 642831, 642832, 642891 and 642892. The two fresh seeds add 19,200 configurations to 38,400 archived points. The candidate states are reweighted from the base. They were not directly sampled.

Normalized joint weight overlap exceeded 0.977 for every seed. Fresh rank-normalized split R-hat reached 1.0101 rounded upward across reference energy, log weight and lowest charge and spin powers. The joint estimate beat the previous one in all six seeds, all twelve halves and every leave-one-chain comparison. An alternative integrated estimator gave −0.279 ± 0.125 µHa/e on the fresh samples for joint versus previous. It shares samples with the primary estimator.

Errors use the largest of chain influence, delete-one-chain jackknife and block estimates at lengths 20, 50, 100 and 200. Seeds are combined within each starting state and then across states, taking the larger of propagated and observed standard errors. These estimates do not account for unknown systematic bias, model selection or changes of density or system size. Pooled absolute energies average two different wavefunctions and must not be submitted as a single checkpoint score.

## Checkpoints and reproduction

Use [combined/states/state.py](combined/states/state.py) together with either joint_310052.npz or joint_685120.npz in [the same directory](combined/states). The conditional files are useful controls with the earlier sign structure. Enable JAX double precision. The adapter expects the original instance dictionary and a batch of physical coordinates. [Parity checks](combined/parity.json) include exchange, translation, wrapping, reflection and log amplitudes on eight configurations per checkpoint, plus 20 forward versus inverse kinetic checks.

From this directory in the branch, run the following with Python, NumPy and SciPy. The adjacent HEG2D-wave-backflow directory supplies shared replay helpers, archived bridge series and the previous fit.

```sh
sha256sum -c SHA256SUMS
python choose_combined.py
python replay_combined.py
```

For full regeneration, copy the contents of HEG2D-triads, HEG2D-wave-backflow and then HEG2D-joint-wave into a disposable copy of their parent neural directory, preserving the subdirectories inside each. Use the dependencies from [the amplitude package](../HEG2D-triads). These commands reuse the supplied raw trajectories. Run sample_combined.py before prep_combined.py only to generate replacement samples in a separate working copy. Remove the frozen summary in that copy if recording a new run.

```sh
source ./env.sh
g++ -O3 -march=native -ffast-math -shared -fPIC orbit_hessian.cpp -o flow/orbit.so
python prepare_flow.py
python prepare_flow.py new
python prep_combined.py
python fit_combined.py
python choose_combined.py
python eval_combined.py
python combined_controls.py
python bridge_combined.py
python replay_combined.py
python export_combined.py
python check_combined.py
```

The new experiment code extends the Apache-2.0 research implementation.
