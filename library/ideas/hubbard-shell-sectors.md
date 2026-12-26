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
