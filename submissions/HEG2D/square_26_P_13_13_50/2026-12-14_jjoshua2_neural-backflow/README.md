# Neural Jastrow and fixed-feature backflow on HEG2D/square_26_P_13_13_50

This entry submits the frozen `bf2_frozen.npz` state with a direct variational Monte Carlo measurement of **−0.019803177829001664 ± 7.816289873779722×10⁻⁷ Hartree per electron**. The uncertainty is an estimated standard error of the mean. The instance is a two-dimensional homogeneous electron gas with 26 electrons, 13 of each spin, in a square periodic cell at `rs=50` bohr and Gamma twist. The cell side is `sqrt(26*pi)*50` bohr. The Hamiltonian includes the full Ewald interaction, uniform neutralizing background and Madelung term. This is a variational expectation value; no projection, finite-size correction, twist averaging or extrapolation was applied.

## State and provenance

The starting point is the earlier [49-parameter extended Slater–Jastrow–backflow state](https://github.com/jjoshua2/open-problems/tree/b0f80c4f55128d35eff73a30f67d0d1f332e3238/research/heg2d-rs50), submitted separately in [QMBL issue #12](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/12). That state transferred parameters from the `rs=30` checkpoint in [patunz/qmbl-heg2d](https://github.com/patunz/qmbl-heg2d/tree/7ea9812f993ef36a26f9329a588ad6525f91a86e), associated with [Open Problems PR #7](https://github.com/quantum-many-body-leaderboard/open-problems/pull/7). The original authors and Claude Code are credited for that base ansatz and checkpoint. This entry has a different checkpoint and wave function from issue #12; it does not alter the baseline submission or its measurement.

A positive neural Jastrow factor adds a shared 12-input, 64-hidden-unit tanh network, summed over electrons, to the log magnitude. Its inputs are six smooth periodic radial-density features for each of same-spin and opposite-spin neighbors. This stage fitted 896 neural coefficients while holding the original 49 fitted parameters fixed. The resulting neural Jastrow checkpoint is then frozen.

The final extension changes the coordinates supplied to the two Slater determinants. Six smooth periodic, spin-resolved radial vector channels are gated by a constant and eight fixed tanh features of the local radial environment. Stochastic reconfiguration fits the resulting 54 backflow readout coefficients. The original Jastrow terms and neural Jastrow parameters remain fixed. This is a backflow model with fixed neural features and a trained readout. It can change the nodal surface. Zero new readout coefficients recover the neural Jastrow state.

The complete state has **999 coefficients fitted across the successive stages**: 49 original, 896 neural Jastrow and 54 added backflow coefficients. Only the last 54 are optimized during backflow training. Another 104 fixed random projection weights and biases, generated with seed 637881, are not included in that fitted count. The two original constrained cusp coefficients are also excluded. The architecture respects same-spin permutation symmetry and periodic boundaries. Numerical exchange and periodicity checks are recorded below; those checks are not a proof of an exact coalescence cusp condition.

Code and checkpoint are Apache-2.0. Their immutable versions are given in `metadata.yaml`. The official parity input configurations and combination provenance are preserved in [the verification evidence](https://github.com/jjoshua2/open-problems/tree/7229d94e05c57447de12e408615d793b104a213a/research/heg2d-rs50/neural/verification/backflow). The checkpoint SHA-256 is:

```text
ce013157bf7b523e5354bb45b78eab25e1cb0f749b561ecf454428c4778caf30
```

## Training and checkpoint selection

The neural Jastrow stage used 24 batches of 24 chains × 128 configurations, followed by 24 refinement batches of 32 chains × 256 configurations. The frozen neural checkpoint averages refinement checkpoints 16–23, restores the base arrays exactly, and rounds neural values through float32 before storing them as float64. Its exact provenance is preserved in the [neural experiment files](https://github.com/jjoshua2/open-problems/tree/ede42f77849cdda4363cbd40599c0d7cc2a4f8da/research/heg2d-rs50/neural).

Backflow pilot seed 983121 used 12 measured batches of 24 chains × 128 configurations, then averaged checkpoints 6–11. Final refinement seed 558313 used 24 measured batches of 32 chains × 256 configurations, totaling 196,608 sampled configurations, with learning-rate scale 75, regularizer 0.06, trust limit 0.025, thinning 20 and first-batch burn-in 12,000. Subsequent batches used 500 burn-in proposals. The optimizer limits coefficient increments to 0.015. These are optimizer constraints; scoring does not clip energy samples.

The refinement workflow specified the average of checkpoints 16–23 before fresh-seed evaluation. Checkpoints are saved before each update, so these contain 16–23 completed refinement updates; the final computed update 24 was discarded. The final checkpoint was copied byte-for-byte from [workflow run 49391063228](https://github.com/jjoshua2/open-problems/actions/runs/49391063228), artifact 16808813478. All six frozen base arrays match the preceding neural Jastrow checkpoint exactly. `checkpoint-provenance.json` records the coefficient values, artifact digest and averaging range. No evaluation seed was used to select the lowest measured training batch.

## Measurement

The submitted value in `metadata.yaml` comes from **direct sampling of this frozen state**, seed 662707, with 48 independent chains and 1,024 measured configurations per chain: 49,152 configurations in total. Each chain starts from a random configuration, runs 16,000 all-electron Gaussian Metropolis burn-in proposals, and uses 30 proposal steps between successive saved measurements. Proposal width adapts only during burn-in. The measured acceptance was 0.4999532. The local energy uses analytic kinetic derivatives plus the Ewald potential.

The standard error is the largest of the independent-chain SEM and time-block estimates with block lengths 10, 20, 50, 100, 200 and 400 within each chain. The selected SEM is `7.816289873779722e-7` Ha/electron; the independent-chain estimate is `7.443332190417229e-7`. The block estimates use complete blocks at each tested size. The first- and second-half means are `-0.019803827433228574` and `-0.01980252822477475`; all 48 chain means are retained. No energy samples were clipped or removed from the reported mean. `log.txt` includes the direct measurement and both `op_verify.py logpsi-check` outputs. `bf2_direct.json` preserves the original measurement artifact byte for byte.

A separate bridge-mixture measurement, seed 778924, uses 48 chains × 768 configurations, burn-in 16,000 and thinning 26. It estimates candidate minus frozen neural Jastrow energy as `-1.0851653847662734e-6 ± 1.8336760661007424e-7` Ha/electron. Both estimates use the same mixture sample and bounded posterior mixture weights, with chain/time-block uncertainty for the difference. The weight-overlap ESS fractions are 0.99736 and 0.99543; they describe weight overlap, not autocorrelation-adjusted sample counts. This paired comparison is supporting evidence and is not the energy entered in `metadata.yaml`. Its complete summary is `bridge.log`. An independent chain jackknife and bootstrap preserve the gain. A custom diagnostic finds slower mixing in the auxiliary mixture fraction (split R-hat 1.05966), although energy and difference diagnostics are at most 1.005; this caveat remains. The saved arrays and reproducible audit are available in the [research review](https://github.com/jjoshua2/open-problems/tree/7246038e51428e86028d69cc0c050ff28fd39744/research/heg2d-rs50/neural/review). These auxiliary statistics are separate from the official verifier gates.

### Reproduce the submitted measurement

Using Python 3.13, from a checkout of the public repository:

```sh
git checkout ede42f77849cdda4363cbd40599c0d7cc2a4f8da
python -m pip install -r research/heg2d-rs50/requirements.txt
cd research/heg2d-rs50/neural
printf '%s\n' 'ce013157bf7b523e5354bb45b78eab25e1cb0f749b561ecf454428c4778caf30  bf2_frozen.npz' | sha256sum -c
python train_backflow.py --init bf2_frozen.npz --eval --seed 662707 --chains 48 --samples 1024 --burn 16000 --thin 30 --out bf2_direct
```

The pinned requirements are NumPy 2.3.5, SciPy 1.17.0, Numba 0.65.1 and JAX 0.9.0.1. The command loads the frozen state and takes one measurement batch; `--eval` performs no optimization. Reproduction can vary numerically across environments. An independent measurement changes `--seed` while keeping the checkpoint fixed.

## Validation

The frozen state passed analytic-versus-JAX checks on three configurations, with maximum energy difference `5.62e-16` Ha/electron, parameter-gradient difference `6.99e-12`, and passing sign, same-spin exchange, periodicity and zero-residual comparisons. Exact output is in `analytic-check.log`. These are implementation checks, not an official score.

### Completed official verifier measurements

Both fresh seeds in [run 49409445266](https://github.com/jjoshua2/open-problems/actions/runs/49409445266) qualified using unmodified verifier revision `8462983568a1e942031f80d1514c51275f896991`. Each used 65,536 samples. The frozen checkpoint checksum, analytic derivative checks, official logpsi parity, and all physics gates passed. The adapter supplies only the wave function; the verifier independently constructs the local energy and samples the state.

| Seed | Energy (Ha/electron) | SEM | Status |
| --- | ---: | ---: | --- |
| 821101 | -0.019801925272232308 | 6.7417553876109863e-07 | warn; qualified |
| 821102 | -0.019802718885233446 | 6.7187437227348118e-07 | warn; qualified |

The unmodified official `op-verify combine` command returned **`verified: true`**, with no problems and cross-seed disagreement **0.83380 combined SEM**. Its combined energy is **-0.019802323435465858 ± 4.7589842363634892e-07 Ha/electron**, 0.72905% below the listed Tanatar–Ceperley VMC comparison value. The raw combiner reports `new_record: true` against that listed value. This is an entrant-side software result; maintainer review, independent measurement and leaderboard acceptance remain pending. It is not an exact-ground-state claim.

Retained statistical warnings:

- Seed 821101: rhat: max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0199; tails: Hill tail index 2.95 (sqrt-n 3.76, 0.1% 2.95).
- Seed 821102: rhat: max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0197; modes: high-log|psi| chains 0.008 at +1.07, weight 0.066.

Raw `score-*.json`, `logpsi-check-*.json`, `analytic-check-*.json`, `combined-official.json` and `official-summary.json` accompany this submission. `metadata.yaml` still contains the separately measured direct VMC value and its 49,152 samples; verifier values are reported separately. `checkpoint-provenance.json` preserves the snapshot made before scoring, so its historical pending field does not describe the completed status recorded here.

Aggregate scorer wall time was 1479.41 seconds across the two CPU jobs, additional to the other recorded costs. The jobs ran concurrently; this sum is neither elapsed end-to-end time nor CPU core-seconds.

## Compute

All stages used CPUs, with zero GPU-hours. Recorded costs are:

| Stage | Hardware allocation | Recorded cost |
|---|---|---|
| Original 49-parameter training and local measurements | Intel Xeon Platinum 8573C, four allocated cores | Estimated upper bound 1.4 CPU core-hours |
| Neural Jastrow optimization | Same four-core local allocation | 329.51 seconds wall time |
| Neural paired evaluations | Same four-core local allocation | 61.88 seconds wall time |
| Neural direct evaluation | Same four-core local allocation | 85.74 seconds wall time |
| Backflow pilot optimization | Same four-core local allocation | 100.68 seconds wall time |
| Backflow pilot bridge evaluation | Same four-core local allocation | 103.55 seconds wall time |
| Backflow refinement optimization | GitHub-hosted `ubuntu-latest` CPU runner | 336.81 seconds wall time |
| Refined backflow bridge evaluation | Same GitHub workflow job | 164.19 seconds wall time |
| Submitted direct measurement | Same GitHub workflow job | 135.84 seconds wall time |

Compilation is included in the recorded optimizer/evaluator wall times where it occurred. Other checks and official-verifier runs are additional. The GitHub runner's model and allocated core count were not recorded, so total CPU core-hours are left `null`; wall times are not converted into an invented total. The original 49-parameter stage used 104 measured SR iterations. The neural stages used 48 measured batches; the backflow stages used 36 measured batches. The checkpoint timing convention above distinguishes measured batches from saved updates.

## AI involvement

GPT-6.2 in ChatGPT performed the historical implementation, optimization and measurements, building on the separately credited `patunz`/Claude Code checkpoint. GPT-6 Astra Pro in ChatGPT continued verification, evidence preservation and submission preparation. The human selected the research goal and authorized the experiments and submission; no independent human scientific review is claimed. Historical work is not reattributed to the continuation model.

## What the comparison resolves

The backflow and neural Jastrow official combined scores differ by 1.8342513438338037e-07 ± 6.8182986379128546e-07 Ha/electron (backflow minus neural), only 0.269 combined SEM. Their absolute measurements therefore do not resolve a backflow advantage. The separate paired bridge estimate supports a small improvement, with its auxiliary mixing caveat retained. The backflow checkpoint and submission choice were frozen before these official scores; no checkpoint was selected using the lower of the two noisy absolute estimates.
