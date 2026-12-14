# Neural backflow pilot (HEG2D, rs=50)

Frozen reference: neural Jastrow state `refine_frozen.npz` (945 fitted parameters, earlier 49-parameter submission unchanged). Add a smooth periodic vector displacement to the original backflow coordinates used by the two Slater determinants only; keep all earlier Jastrow terms frozen. Six spin-resolved radial vector channels are gated by a constant and eight fixed tanh features of the local radial environment. Optimize their 54 readout coefficients by stochastic reconfiguration. This is a fixed-feature neural backflow pilot, not a fully trained deep network. Zero readout recovers the prior neural state exactly.

The checkpoint is stored as the unchanged neural base plus exact float64 coefficients. Reconstruct locally:

```sh
python materialize_backflow.py
python check_backflow.py --state bf1_avg.npz
python compare_backflow.py --state bf1_avg.npz --chains 32 --samples 512 --out bridge1
```

Training reproduction:
```sh
python train_backflow.py --iters 12 --chains 24 --samples 128 --out bf1
python average_backflow.py --out bf1_avg.npz bf1_0{06,07,08,09,10,11}.npz
```

Training seed 983121; 36,864 sampled training configurations, 100.68 seconds wall time on four CPU cores including compile; 12 readouts, averaged checkpoints 6–11 without selecting the best noisy batch. Independent bridge-mixture evaluation used seed 844901, 32 chains × 512 samples, burn 12000, thin 26. Both energies are weighted by bounded posterior mixture fractions with independent-chain/block uncertainty; this avoids unbounded ordinary reweighting near moved nodes.

Candidate minus neural Jastrow: -3.2001689107344355e-7 ± 6.602083617363033e-8 Ha/electron (4.85 SEM). Weight ESS fractions 0.99967 and 0.99958; serial correlation separately addressed in SEM. Absolute energies -0.01980173034 ± 1.63248e-6 (candidate), -0.01980141032 ± 1.64080e-6 (reference). This is a small positive pilot, not an official verifier result.

Analytic energy and parameter derivatives checked on three configurations with a nonzero random readout: max energy difference 5.66e-16 Ha/electron, max parameter gradient difference 3.30e-12, and sign, exchange, periodicity, and zero-residual tests passed. The local paired comparison took 103.55 seconds. No GPU. Earlier neural candidate official verifier results tracked separately.

Next: independent direct sampling and higher-statistics refinement, with a preselected average and fresh-seed comparison; retain original if the improvement does not replicate.

## Higher-statistics refinement (2026-12-14)

[Run 49391063228](https://github.com/jjoshua2/open-problems/actions/runs/49391063228) completed with training seed 558313, 24 batches of 32 chains × 256 configurations, for 196,608 sampled training configurations. The workflow specified averaging checkpoints 16–23 before evaluating a fresh seed. These checkpoints are saved before updates, so they represent 16–23 completed refinement updates; the final computed update 24 was discarded. Training wall time 336.81s.

The resulting exact checkpoint is `bf2_frozen.npz` (SHA-256 `ce013157bf7b523e5354bb45b78eab25e1cb0f749b561ecf454428c4778caf30`), copied byte-for-byte from the workflow artifact. The six base arrays match `refine_frozen.npz` exactly. It has 999 fitted parameters in total: 49 original, 896 neural Jastrow, 54 new backflow coefficients. The 104 fixed random feature constants are not counted as fitted parameters. Exact coefficients and provenance are in [refinement/checkpoint.json](refinement/checkpoint.json).

Fresh bridge-mixture evaluation, seed 778924, 48 × 768 configurations:

- Candidate minus frozen neural Jastrow: **-1.0851653847662734e-6 ±1.8336760661007424e-7 Ha/electron** (5.92 estimated SEM).
- Candidate absolute energy: -0.019802879570999084 ±9.453653208926626e-7 Ha/electron.
- Reference absolute energy: -0.019801794405614317 ±9.783699977112696e-7 Ha/electron.
- Weight overlap ESS fractions: 0.99736 and 0.99543. These describe importance-weight overlap only; they are not autocorrelation-adjusted sample counts. The reported SEM includes chain and time-block estimates.

Independent direct candidate sampling, seed 662707, 48 × 1024 configurations: **-0.019803177829001664 ±7.816289873779722e-7 Ha/electron**. First- and second-half means are retained in the raw JSON. The bridge and direct estimates are consistent. No energy samples were clipped for either measurement.

The final-state analytic/JAX derivative check passed all three configurations: maximum energy difference 5.62e-16 Ha/electron, parameter-gradient difference 6.99e-12, and sign/exchange/periodicity/zero-residual checks all passed. Training and both check logs are retained in [refinement](refinement). This validation compares implementations and symmetries; it is not an official score or proof of an exact cusp condition.

The next frozen-state official verifier seeds are 821101 and 821102, with 65,536 samples each. The trained state will not be changed using their results. Both measurements subsequently completed and qualified; their results are recorded below.

## Independent implementation and statistical review

[Implementation review](review/REVIEW.md) found no blocking chain-rule, symmetry, or bridge-estimator error. It identified the inherited limitation of claiming exact full-wave-function cusps from fixed scalar pair-Jastrow coefficients alone, and the `tee` pipeline failure-handling issue; the workflow now explicitly uses bash with pipefail. Frozen parameters and historical measurements are unchanged.

[Statistical review](review/STATISTICS_REVIEW.md) reproduced the bridge ratios. Whole-chain jackknife SEM is 0.13782 microhartree/electron, estimated ratio bias 0.001195 microhartree/electron, and the 20,000-resample bootstrap interval is [-1.3640, -0.8303] microhartree/electron. The production reported SEM of 0.18337 is more conservative. The custom auxiliary mixture-fraction R-hat is 1.05966, while energy and difference R-hat are at most 1.005; retain this slower-mixing caveat. These auxiliary diagnostics are not official verifier gates, and no production samples were trimmed.

The raw bridge arrays are preserved in [refinement/bf2_bridge.npz](refinement/bf2_bridge.npz), SHA-256 `bbf138c8e9ee9d3e16db17617c62a21cf2c2771bce7d57d4fc39ba3fad32d5c8`. Reproduce the statistical audit from this directory:

```sh
python review/audit_statistics.py --bridge refinement/bf2_bridge.npz --bridge-report refinement/bf2_bridge.json --direct refinement/bf2_direct.json --neural-scores verification/neural/score-981265.json verification/neural/score-981266.json --out statistics-review.json
```

## Completed frozen-state official verification

Both fresh seeds in [run 49409445266](https://github.com/jjoshua2/open-problems/actions/runs/49409445266) qualified using unmodified verifier revision `8462983568a1e942031f80d1514c51275f896991`. Each used 65,536 samples. The frozen checkpoint checksum, analytic derivative checks, official logpsi parity, and all physics gates passed. The adapter supplies only the wave function; the verifier independently constructs the local energy and samples the state.

| Seed | Energy (Ha/electron) | SEM | Status |
| --- | ---: | ---: | --- |
| 821101 | -0.019801925272232308 | 6.7417553876109863e-07 | warn; qualified |
| 821102 | -0.019802718885233446 | 6.7187437227348118e-07 | warn; qualified |

The unmodified official `op-verify combine` command returned **`verified: true`**, with no problems and cross-seed disagreement **0.83380 combined SEM**. Its combined energy is **-0.019802323435465858 ± 4.7589842363634892e-07 Ha/electron**, 0.72905% below the listed Tanatar–Ceperley VMC comparison value. The raw combiner reports `new_record: true` against that listed value. This is an entrant-side software result; maintainer review, independent measurement and leaderboard acceptance remain pending. It is not an exact-ground-state claim.

Retained statistical warnings:

- Seed 821101: rhat: max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0199; tails: Hill tail index 2.95 (sqrt-n 3.76, 0.1% 2.95).
- Seed 821102: rhat: max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0197; modes: high-log|psi| chains 0.008 at +1.07, weight 0.066.

Raw `score-*.json`, `logpsi-check-*.json`, `analytic-check-*.json`, `combined-official.json` and `summary.json` are in [verification/backflow](verification/backflow). The submitted own measurement remains the direct VMC value from 49,152 samples; verifier values are reported separately. `refinement/checkpoint.json` preserves the snapshot made before scoring, so its historical pending field does not describe the completed status recorded here.

Aggregate scorer wall time was 1479.41 seconds across the two CPU jobs, additional to the other recorded costs. The jobs ran concurrently; this sum is neither elapsed end-to-end time nor CPU core-seconds.


### What the comparison resolves

The backflow and neural Jastrow official combined scores differ by 1.8342513438338037e-07 ± 6.8182986379128546e-07 Ha/electron (backflow minus neural), only 0.269 combined SEM. Their absolute measurements therefore do not resolve a backflow advantage. The separate paired bridge estimate supports a small improvement, with its auxiliary mixing caveat retained. The backflow checkpoint and submission choice were frozen before these official scores; no checkpoint was selected using the lower of the two noisy absolute estimates.
