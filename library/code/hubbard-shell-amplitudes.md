---
title: Shared QR evaluation for an active pair of orbitals or holes
kind: wavefunction
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/1c366f6d6e68ba8706e8fb5f8af6f7cbaca976f0/research/hubbard-shell-sectors/shell_amplitudes.py
licence: unspecified
models: Hubbard
formulas: hubbard-shell-sectors
tests: test_shell.py
experiments: E-131
added: 2026-12-25, Codex
---

[Real-valued determinant evaluator](../../research/hubbard-shell-sectors/shell_amplitudes.py) and [usage notes](../../research/hubbard-shell-sectors/NEXT.md). Supply the shared core and two sets of active columns after applying a common orbital map. A thin QR plus two complementary directions gives the signed table of all one-particle or one-hole choices per group. Only the determinant amplitudes have been tested. The response contractions, sign stability near cancellations and sampler require validation on each production host.
