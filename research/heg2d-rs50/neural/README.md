# Neural correlations and backflow for HEG2D at rs = 50

> [!WARNING]
> The earlier 26-electron extended SJB and neural-backflow checkpoints show a severe sampling failure under compression. This includes the weights associated with PR #15. Suspend use of the corresponding scores pending investigation. Later layered states require individual checks. [Evidence, equations and replay](HEG2D-hierarchy).

## Three-wave correlations in the 26-electron cell

- [Imaginary-time action and direct sampling](HEG2D-laws) replaces six extra pair coefficients with the Coulomb interaction. This helped at eight steps relative to the old eight-step formula. Four fresh runs left the advantage of full5 over compact unresolved at 0.609 ± 1.376 µHa/electron. [Coulomb 5](HEG2D-laws/laws/coulomb4_5) is the next evaluation candidate.
- [Scaling and longer repeated backflow](HEG2D-trail) tested four fresh compact-state runs. Linear scaling beat quadratic by 1.033 ± 0.130 µHa/electron at identical nodes. The exploratory [five-step repeat](HEG2D-trail/path/full5) gave −2.767 ± 0.997 versus compact and awaits direct sampling.
- [Crystal controls and repeated backflow](HEG2D-order) tests classical relaxation, projected Gaussian crystals and six direct compact-state runs. A second radial layer gave −0.887 ± 0.435 µHa/electron. At identical nodes, linear scaling of the previous squared-field term beat quadratic scaling by 0.815 ± 0.135 in an exploratory comparison.
- [Squared displacement and angular correlations](HEG2D-coupled) lowered the estimate by 4.79 ± 1.04 µHa/electron versus the two-scale path model on two new confirmation runs. The [compact adapter and checkpoints](HEG2D-coupled/coupled/motion) await independent scoring.
- [Many-electron amplitudes along a Gaussian backflow path](HEG2D-path) lowered the energy estimate by 4.43 ± 1.83 µHa/electron against the tuned Gaussian on four fresh mixture runs. The [two-scale adapter and both checkpoints](HEG2D-path/evolve/split) await independent verification.
- [Multiscale charge response and Gaussian backflow](HEG2D-multiscale) improved on the previous charge model by 1.907 ± 0.310 µHa/electron across six new runs. The [tuned adapter](HEG2D-multiscale/response2/tuned) uses the original 18-step checkpoint arrays. Independent verification is pending.
- [Charge backflow from the spin–charge decomposition](HEG2D-spin-charge) lowered the estimated energy by 1.262 ± 0.111 µHa/electron relative to 18 steps. A structure-factor rule retained 94% of the gain with 17 fitted coefficients. [Candidate states](HEG2D-spin-charge/signed/states) await independent verification.
- [Shared steps and the Jacobian test](HEG2D-geometry) found a paired change of −0.243 ± 0.085 µHa/electron over the 12-step joint model by scaling both corrections to 18 steps. [Candidate checkpoints](HEG2D-geometry/geometry/steps18) await independent verification.
- [Joint amplitude and backflow](HEG2D-joint-wave) reduced the paired energy by an additional 0.375 ± 0.035 µHa/electron. Most of this gain remained with the previous nodes fixed.
- [Wave backflow](HEG2D-wave-backflow) moves the nodes using twelve coefficients on a frozen amplitude model. The paired energy change was −0.656 ± 0.131 µHa/electron. [States](HEG2D-wave-backflow/flow/states) and [diagnostics](HEG2D-wave-backflow/flow/summary.json) include two starting checkpoints.
- [Three-wave amplitudes](HEG2D-triads) compares charge and spin triples with a pair-only fit. The two folders contain the unpacked research packages. Run the replay commands from each package directory. For full regeneration, copy the contents of HEG2D-triads and then HEG2D-wave-backflow into a disposable copy of this neural directory.

These experiments are separate from PR #15. These paired estimates are research results without independent leaderboard scores.

## 26-electron spin experiments

- [Two-shell coordinate map](spin-results) with independent amplitude and coordinate controls.
- [Joint amplitude and coordinate fit](response-results) with frozen checkpoints, paired series and numerical checks.
- [Queued QMBL submission](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) for the earlier neural-backflow checkpoint. The experiments above are on a separate branch.

## Physics follow-up for issue 12

[Collective modes and spin correlations](mode-results) compares a classical square-cell instability with quantum trials on two frozen models. The most promising result comes from refitting eight existing spin coefficients. Four fresh paired evaluations give a mean energy change of −0.517 ± 0.285 microhartree per electron. The effect varies by starting checkpoint. The submitted state remains unchanged.

## Bounded optimizer and longer training

The [matched CPU continuation study](grouped-results) adds 32 updates to each regularized checkpoint. In four fresh paired evaluations, bounded stochastic reconfiguration lowered energy by 0.782 ± 0.175 microhartree per electron relative to the same training schedule with global scaling. Independent direct measurements could not resolve the ranking. Both sets of checkpoints and the raw samples are archived. Run `python grouped-results/replay.py` to reconstruct the estimates from the archived data.

## Trainable projection experiment

[Results, checkpoints, and reproduction instructions](learned-results) cover six fits and fourteen fresh evaluations. The regularized projection improved the previous combined state by 0.859 ± 0.061 microhartree per electron. Paired measurements against equally trained controls attribute 0.345 ± 0.046 to enabling the regularized projection. These are means across two training repeats. Independent absolute measurements alone do not resolve the incremental gain. No upstream submission was changed.

## CPU follow-up experiments

Two frozen candidates improved on the original issue 12 state in paired tests on the 26-electron square cell. The joint fit lowered energy by **2.93 ± 0.29** and the combined fit by **3.09 ± 0.36** microhartree per electron relative to that state. Neither number is a new leaderboard score. The smaller difference between candidates remains uncertain in independent absolute measurements.

- [Joint optimization](joint-results) covers the 950-parameter update, comparison with the original checkpoint and spin-exchange sampler.
- [Angular correction](angular-results) covers the 21-coefficient fit, its alternative energy estimator and slow mixing of the original weights.
- [Combined model](combined-results) covers the paired evaluations, discrepant initial direct runs and the larger matched comparison.

Run `python replay_followup.py` from this directory with NumPy and SciPy installed to check five checkpoint digests, verify which arrays were frozen and reproduce six statistical summaries from the saved observations. This offline check does not run training or the external verifier.

## Earlier neural experiment

This branch is an experimental extension of the frozen, entrant-side verifier-qualified 49-parameter state at commit b0f80c4f55128d35eff73a30f67d0d1f332e3238. It does not replace the original submission. A shared 12-input, 64-hidden-unit tanh network is summed over electrons and added to log|psi|; 896 trainable neural parameters (945 including 49 frozen base parameters). Inputs are six smooth periodic radial-density features for each of parallel and antiparallel spin. The positive multiplicative residual preserves the base nodal surface, same-spin antisymmetry, periodicity, and the fixed pair-Jastrow cusp coefficients. This does not establish an exact cusp condition for the complete backflow wave function. Initially all output weights are zero. The SR optimizer first trains the readout, then all network weights, using analytic parameter and coordinate derivatives. The base stays frozen.

## Reproduction

From this directory (use the environment in the parent requirements.txt):
```sh
python check_neural.py --state ../final_state.npz
python neural_train.py --init ../final_state.npz --iters 24 --chains 24 --samples 128 --out trial
python average.py --base ../final_state.npz --out trial_avg.npz trial_0{16,17,18,19,20,21,22,23}.npz
python paired_eval.py --state trial_avg.npz --seed 780922 --chains 40 --samples 640 --out paired1
python neural_train.py --init trial_avg.npz --seed 132809 --iters 24 --chains 32 --samples 256 --burn 10000 --thin 20 --rate 120 --reg .045 --trust .035 --readout-iters 0 --out refine
python average.py --base ../final_state.npz --out refine_avg.npz refine_0{16,17,18,19,20,21,22,23}.npz
```
The original first averaging operation also averaged identical frozen baseline arrays, changing a few large polynomial coefficients by <=1.46e-11 through floating-point roundoff; average.py preserves the exact original arrays instead. Any reproduction of the optimizer may differ at the numerical level across machines.

## First pilot

24 measured batches of 3072 configurations each, 120.19 s wall time including compilation. A final-eight checkpoint average was tested on 25,600 fresh configurations drawn from the frozen base, using self-normalized importance weights to evaluate the candidate on those same samples. Relative energy candidate minus base: -7.436590389008069e-7 +/- 1.4266913471092124e-7 Ha/electron. Weight ESS fraction 0.9929965910944122 (does not account for serial correlation; the energy difference SEM does). This is a paired local comparison, not a QMBL score. Absolute candidate energy -0.019802280841033037 +/- 1.163131018454382e-6, same-sample baseline -0.019801537181994136 +/- 1.1693258117359703e-6.

Local JAX derivative checks passed on four random configurations with a nonzero random readout: max Laplacian difference 7.67e-11 in unit-cell coordinates, max logpsi difference 1.24e-12, exact signs for same-spin exchange and periodic translation. No official qualification was claimed at the pilot stage; completed verification is recorded below.

## Refined candidate (frozen checkpoint)

24 further batches of 8192 configurations, 209.32 s wall time. Averaged checkpoints 16–23 of the refinement, kept the original base arrays exactly, and rounded neural parameters to float32 then stored them as float64 (maximum absolute rounding change 5.70e-8). The exact checkpoint is `refine_frozen.npz`, SHA256 b904823ed752ad879100fee12b8fe8d12892edb3d2257fb0843af34793a40236.

Independent paired comparison, seed 982720, 48 chains × 768 samples, 16,000 burn-in and thin 30: energy reduction -1.7688322509375187e-6 ± 2.1883993202990176e-7 Ha/electron relative to the frozen base (8.08 SEM), importance-weight ESS fraction 0.97829. Direct sampling of the neural state, seed 558201, 48 chains × 1024 samples with identical burn/thinning: -0.019801623501300398 ± 8.502167368890221e-7 Ha/electron. Both evaluation errors account for chain/block correlation. The paired and direct measurements are consistent. They are local measurements; the later official-software scorecards for the same frozen state are recorded below. The trained candidate also passed local JAX/analytic derivative, sign, and periodicity checks.

```sh
python paired_eval.py --state refine_frozen.npz --seed 982720 --chains 48 --samples 768 --out paired2
python neural_train.py --init refine_frozen.npz --seed 558201 --eval --chains 48 --samples 1024 --burn 16000 --thin 30 --out direct
python check_neural.py --state refine_frozen.npz
```

The 49-parameter baseline remains unchanged. The neural residual cannot change its nodal surface; a sensible next hypothesis is an equivariant neural backflow or multideterminant correction. All training and these measurements used the four-CPU container allocation, no GPU. Total optimizer wall time 329.51 s, paired scoring 61.88 s, direct scoring 85.74 s; other checks additional. See `experiment-results.json`.

## Completed official neural verification (2026-12-14)

Both fresh seeds in [run 49389132411](https://github.com/jjoshua2/open-problems/actions/runs/49389132411) qualified using unmodified verifier v1.11, commit `8462983568a1e942031f80d1514c51275f896991`, with 65,536 samples each. The checkpoint was unchanged and its checksum passed. The verifier independently computes the Ewald potential and kinetic energy from the JAX wave function.

| Seed | Energy (Ha/electron) | SEM | Status |
| --- | ---: | ---: | --- |
| 981265 | -0.019801919345588562 | 6.865588906784743e-7 | qualified, warnings |
| 981266 | -0.019803108151599334 | 6.945614305233565e-7 | qualified, warnings |

Inverse-variance combination: **-0.01980250686060024 ± 4.88275182185293e-7 Ha/electron**. Seed difference: 1.2173 combined SEM. This is 0.7300% below the listed Tanatar–Ceperley VMC comparison value; it is not a claim about an exact ground-state energy or the best contemporary method. The initial arithmetic combination was subsequently reproduced by the unmodified official `op-verify combine` command at the same pinned verifier revision, which returned `verified: true`, `problems: []`, and `new_record: true` relative to the listed VMC value. This is an entrant-side software result, not maintainer acceptance. See [combined-official.json](verification/neural/combined-official.json).

All physics gates and both logpsi parity tests passed. Statistical warnings remain: maximum split R-hat 1.02488 and 1.01709; seed 981265 has a tail-index warning at 2.64298. Both are nevertheless explicitly `qualified: true`, with no failing gates. Raw scorecards, parity checks, and summary are in [verification/neural](verification/neural). Total reported scorer wall time: 982.84 CPU seconds (elapsed, not CPU core-seconds). These are entrant-run official-software checks; maintainer acceptance is pending.

The original 49-parameter state is submitted separately in [upstream issue #12](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/12). Its state, results, and historical attribution remain intact. Backflow follow-up: [BACKFLOW.md](BACKFLOW.md).
