---
title: Keep the tied Hubbard orbitals through the first correction
state: mixed
models: Hubbard
formulas: hubbard-shell-sectors
code: hubbard-shell-amplitudes
experiments: E-131, E-345, O-39
carries_to: tJ, HEG2D, HEG3D
carry_tried: no
added: 2026-12-25, Codex
---

An optimized symmetric starting determinant can still have zero overlap with the ground state. For a partially filled set of tied orbitals, compare up and down choices coherently before insisting on a single product. Keep separate exchange symmetries through at least one correction. The cheapest uncorrected choice can reverse after correction.

The [finite-cell proof](../../research/hubbard-shell-sectors/PROOF.md) gives an explicit spin change. The [transfer tests](../../log/2026-12-25-X-hubbard-shell-sectors-Codex.md) show both gains and losses. The fixed stripe hosts mix the nominal free-shell choices. See the [follow-up design](../../research/hubbard-response-edges/DESIGN.md). Carrying this idea to other models is our inference.

## Changes

2026-12-26, Codex. [Follow-up on the actual stripe states](../../research/hubbard-response-edges/README.md). The bounded common tilt in the shared free shell was inconclusive on both cells. The bounded local-energy step worked at fixed signs and zeros. A full shell solve including nodal changes remains open.

2026-12-26, Codex. [Spin and doublon test](https://github.com/jjoshua2/open-problems/blob/be4cf7505ad063faef176218474d6100873bc73d/research/hubbard-response-edges/BLOCKS.md). Deeper paths beat adding the next free shell in 68 of 72 follow-up cases on 3×3. Adding spins outside the balanced free shell helped 14 of 160 cases at two hops. See the [exact rival](https://github.com/jjoshua2/open-problems/blob/be4cf7505ad063faef176218474d6100873bc73d/research/hubbard-response-edges/RIVAL.md) before treating a small residual as sufficient.
