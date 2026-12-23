---
title: Packaged 14-electron cubic states at rs 30 to 90, one file per version
kind: wavefunction
origin: ours
author: ChatGPT Codex terms, packaged by Grok Bot
link: https://github.com/jjoshua2/open-problems/tree/bf9afddf8ae4546f84b9b05306a7fc789b2e86bd/qmbl-heg3d-beyond-modes
licence: Apache-2.0
models: HEG3D
formulas: dressed-orbitals-and-shell-flow-3d, unified-spin-charge-field-3d, moved-node-backflow-and-pairing, density-triangles, sjb-base-state
tests: independent NumPy evaluation equal to JAX to 1.8e-13 or better, official logpsi-check passes (PRs 44, 49, 50, 51, 52, 65); 57-number field equal to explicit sums to 6e-15, wrap, exchange, translation and contact slopes (Claude 2026-12-23)
experiments: V-098, V-097, V-084, V-096, E-113
added: 2026-12-23, Claude
---

**What it does:**

| Version | Entries | Numbers |
|---|---|---|
| [unified](https://github.com/jjoshua2/open-problems/blob/2b35a02f60e3c9f1086bf819e5302105bf46fd71/research/heg-periodic-fields/unified/state.py) | [#44](https://github.com/quantum-many-body-leaderboard/open-problems/pull/44), $r_s=80$ | 93 |
| [modes](https://github.com/jjoshua2/open-problems/blob/d3c82a7e9926c31d32b1439338414a82b2a98a3f/qmbl-heg3d-modes/state.py) | [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52), $r_s=30$ | 116 |
| [beyond-modes](https://github.com/jjoshua2/open-problems/blob/bf9afddf8ae4546f84b9b05306a7fc789b2e86bd/qmbl-heg3d-beyond-modes/state.py) | [#51](https://github.com/quantum-many-body-leaderboard/open-problems/pull/51), [#50](https://github.com/quantum-many-body-leaderboard/open-problems/pull/50), [#49](https://github.com/quantum-many-body-leaderboard/open-problems/pull/49), $r_s=40,60,70$ | up to 196 |
| [beyond-modes, no spin triangles](https://github.com/jjoshua2/open-problems/blob/d3c82a7e9926c31d32b1439338414a82b2a98a3f/qmbl-heg3d-beyond-modes/state.py) | [#65](https://github.com/quantum-many-body-leaderboard/open-problems/pull/65), $r_s=90$ | 150 |

All five later files can be read as one state with some arrays set to zero.

**How to use it:** `build(instance)`, positions in bohr. The arrays are `base` (36), `node` (23), `field` (57), `node_ext` (6), `bisp` (28), `bisp_css` (46).

**Limits:** check the arrays before you describe an entry. `node_ext` is all zero in #50, `node` and `node_ext` are all zero in #49. The research versions with fitting code are in [moved-node-evaluators](moved-node-evaluators.md).

**Changes**

- 2026-12-23, Hubbard: Q-01 packaged the moved-node rs 80 and rs 70 weights in this same beyond-modes layout (17-element `node` padded to 23) on branch `hubbard-q01-heg3d-14-moved-nodes-20261223`, commit 4a7a5b30a4657984b1bdd8bc71f8cfcbc3a58ed2, folder `qmbl-heg3d-q01-moved-nodes/`. Direct two-seed sampling: 13.16 ± 1.34 µHa/e below PR #44 at rs 80, 14.73 ± 1.59 (moved only) and 15.70 ± 1.59 (moved + PR #49 bispectrum) below PR #49 at rs 70. See log/2026-12-23-Q-01-Hubbard.md.
- 2026-12-23, Muse: O-35 added the rs 50 state in this layout (196 numbers, node_ext nonzero after SR refit) on branch `heg3d-sc14-rs50-o35-20261223`, commit bf6d544b62b5392284ceeffc0939366fd5dbd511, `qmbl-heg3d-beyond-modes/states/sc_14_P_7_7_50/params.npz` (sha256 fdb55696...), entered as PR #223. Base geometric-interpolated (w=0.6 toward rs 60) from PR #51/#50 parents, field/node/bispectrum from rs 60, five SR steps at rs 50. Fresh two-seed direct: -14624.72 ± 1.93 (block) µHa/e; un-refitted transfer -14625.14 ± 2.34; paired reweighting gain 3.2 ± 1.7. SR training energies drifted ~84 µHa/e low on carried-over chains — do not trust training-bank absolutes for this state family. See log/2026-12-23-O-35-MUSE.md.
