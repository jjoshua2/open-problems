# qmbl-heg3d-q01-moved-nodes

Prepared by an AI system (Grok Bot, Hubbard research line), not checked by a person.
Licence: Apache-2.0. Backlog item Q-01 of the research-index branch (includes C-05).

Moved-node states for the 3D simple-cubic 14-electron balanced Gamma cells at rs = 80 and rs = 70,
packaged for comparison with the current weights of PR #44 (rs 80) and PR #49 (rs 70).
No upstream pull request was opened or updated from this branch.

## Files

- `state.py`: the beyond-modes state (byte-identical to `qmbl-heg3d-beyond-modes/state.py` at `bf9afdd`,
  the evaluator PR #49 uses). Arrays: `base` (36), `field` (57), `node` (23), `node_ext` (6),
  `bisp` (28), `bisp_css` (46). JAX entry point `build(instance)`, float64, positions in bohr, spin up first.
  Credits: base Slater-Jastrow-backflow state by patunz (github.com/patunz/qmbl-heg2d, 7ea9812);
  periodic field, moved-node terms and modes by ChatGPT Codex (branch heg-periodic-fields);
  bispectrum terms by Grok Bot.
- `states/sc_14_P_7_7_80/params.npz`: moved-node rs 80 state. `nodes/params-14_80.npz` (1ec3a08, node of 17)
  padded into the beyond-modes layout (node 23 with six trailing zeros, node_ext, bisp, bisp_css zero).
  sha256 d9e99d625977bff4ffe25e9c1fe6de2deaf901c52308f5e4c6bd42834bb32559
- `states/sc_14_P_7_7_80/params_nodes_original_1ec3a08.npz`: the original 17-node-parameter file, for reference.
- `states/sc_14_P_7_7_70/params_moved_only.npz`: moved-node rs 70 state (`nodes/params-14_70.npz` padded;
  bisp and bisp_css zero). sha256 df73509adbe1646631161a6ada7fec85546dec6e4072b7df921afe0c5026336a
- `states/sc_14_P_7_7_70/params_moved_plus_bispectrum.npz`: C-05, the same moved-node rs 70 state with the
  bispectrum arrays of the current PR #49 weights. sha256 fd511c9833398d8e1a666bb508d249c93dc6e3f8d41d8d5ccfffea1146ee29b1

Baselines: PR #44 head c3313898 carries the unified field at 2b35a02 (`unified/params-rs80.npz`, sha256 a488e589...,
base + field, no node terms). PR #49 head c3013028 carries the beyond-modes state at bf9afdd
(`qmbl-heg3d-beyond-modes/states/sc_14_P_7_7_70/params.npz`, sha256 896917ec..., node and node_ext zero, bispectrum on).

## Parity (verify/parity.json)

nodes evaluator vs modes evaluator and vs beyond-modes with padded arrays: max |dlog psi| 1.2e-12 (rs 80),
1.1e-13 (rs 70), no sign mismatch. JAX vs NumPy: <= 4.8e-12.

## Direct sampling, two seeds (verify/direct_combined_s1_s2.json)

Own Metropolis walks, 64 chains, 16 blocks x 16 records per seed, seeds s1 = 2026122301..05 and s2 = 2026122311..15,
32,768 samples per state. Energies in uHa/e.

| State | Energy | R-hat | kinetic balance (sigma) |
|---|---|---|---|
| rs 80, PR #44 | -9488.958 +- 1.046 | 1.0138 | -1.23 |
| rs 80, moved | -9502.117 +- 0.832 | 1.0101 | +1.40 |
| rs 70, PR #49 | -10733.943 +- 1.283 | 1.0116 | -0.22 |
| rs 70, moved only | -10748.671 +- 0.940 | 1.0071 | +1.02 |
| rs 70, moved + bispectrum | -10749.647 +- 0.935 | 1.0062 | +0.04 |

| Difference | dE | sigma |
|---|---|---|
| rs 80 moved - PR #44 | -13.159 +- 1.336 | -9.85 |
| rs 70 moved - PR #49 | -14.728 +- 1.591 | -9.26 |
| rs 70 moved + bispectrum - PR #49 | -15.704 +- 1.588 | -9.89 |
| rs 70 (moved + bispectrum) - moved | -0.976 +- 1.326 | -0.74 |

Reweighting check at rs 80 on the first-seed walks (verify/paired_reweight_s1_80.json): on the PR #44 walk the
moved state is lower by 13.31 +- 0.86 (weight ESS 74%); on the moved walk PR #44 is higher by 15.90 +- 1.89
(weight ESS 42%, less reliable). Both agree in sign and size with the direct difference.

## Official verifier, our own runs (verify/*.json)

`op_verify.py score` (qrec_verify v1.11), seed 171217, 4096 samples, chunk 8.

| State | Energy (uHa/e) | e_loc R-hat | max split R-hat (log\|psi\|) | status |
|---|---|---|---|---|
| rs 80 moved | -9501.226 +- 1.755 | 1.0295 | 1.2366 | fail (R-hat only) |
| rs 70 moved only | -10747.840 +- 2.334 | 1.0359 | 1.2220 | fail (R-hat only) |
| rs 70 moved + bispectrum | -10751.176 +- 2.087 | 1.0242 | 1.2321 | fail (R-hat only) |

All 6 physics gates pass for all three states: madelung, kinetic_estimators, continuity, repeat, antisymmetry, twist.
The kinetic-estimator differences are -0.27, -0.62 and +0.98 sigma. The R-hat failure comes from log|psi| chains,
as in the short 4096-sample runs quoted by PR #44 (max split R-hat 1.2346) and PR #49 (1.2914).

Against the verifier numbers quoted in the PR metadata, same seed and budget (unpaired):
rs 80 moved vs PR #44 (-9489.846 +- 2.454): -11.38 +- 3.02;
rs 70 moved vs PR #49 (-10736.251 +- 2.859): -11.59 +- 3.69;
rs 70 moved + bispectrum vs PR #49: -14.93 +- 3.54.

## Reproduce

    QV_CHUNK=8 python op_verify.py score --instance-file <HEG3D/sc_14_P_7_7_80.json> \
      --state jax:state.py:build --params states/sc_14_P_7_7_80/params.npz --seed 171217 --min-samples 4096 --chunk-size 8
