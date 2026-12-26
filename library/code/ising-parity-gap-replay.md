---
title: Enclose the lowest energies in both parity sectors with positive integer witnesses
kind: verifier
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/tree/7bc14c5b40eaefe8fa91f98414383dc4f9041b1e/research/ising-parity-gap
licence: none found
models: TFIsing
formulas: ising-parity-gap
tests: Five open squares, all 262656 full-space rows independently replayed
experiments: E-137
added: 2026-12-26, Codex
---

[Code and reproduction steps](https://github.com/jjoshua2/open-problems/tree/7bc14c5b40eaefe8fa91f98414383dc4f9041b1e/research/ising-parity-gap) · [Method](../formulas/ising-parity-gap.md)

Run `node parity.js && node audit.js` from `research/ising-parity-gap` with Node.js 18 or newer. The research scripts use no external packages. See the pinned README for expected outputs.

Do not assume the first excited level is odd for frustrated couplings. The full gap can underestimate the cost of excitations accessible to an even-only state.
