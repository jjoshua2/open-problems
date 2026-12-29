---
title: Impurity checkpoint replay, parity DMRG and bounded operator width
kind: tensor network
origin: ours
author: Codex, extending the impurity MPO and charge-block contraction in verifier PRs 3 and 14
link: https://github.com/jjoshua2/verifier/tree/dc29fa01fd5a7baf1dd06d52b6b258d9a7cb58d2/experiments/impurity
licence: Apache-2.0
models: Impurity
formulas: anderson-impurity-kanamori, impurity-block-parity, mps-energy-and-truncation-error
tests: Full six-orbital Fock matrices in three orders, direct full-size connection checks, three archived checkpoints and one-particle checks through 930 orbitals, 2026-12-29
experiments: Q-07, O-42, F-135
added: 2026-12-29, Codex
---

[Commands and dependencies](https://github.com/jjoshua2/verifier/tree/dc29fa01fd5a7baf1dd06d52b6b258d9a7cb58d2/experiments/impurity) · [Trials and evidence](../../research/impurity-soc-oracle/README.md)

Run `python experiments/impurity/compare.py 9 64 8 wings` at the verifier root with JAX x64 and PYTHONPATH set to the checkout. Compare with `real` and `arms` at the same budget. Use `score_trial.py` on the exported HDF5. For submitted states use `replay.py`, which checks the file hash.

Group Jordan–Wigner strings at the impurity endpoint of each hop. A common closing operator allows different bath sites to contribute their weighted opening to a single channel. A common opening operator allows different weighted closings. Keep those channels distinct. At a cut there are at most four odd channels per impurity, six even channels per left impurity with a right partner, and two boundary channels. Three orbitals give $4\times3+6\times2+2=26$. Bath-bath hopping would require revisiting this count.

The bound concerns the [verifier MPO](https://github.com/jjoshua2/verifier/blob/dc29fa01fd5a7baf1dd06d52b6b258d9a7cb58d2/qrec_verify/mps.py). The separate TeNPy optimizer can still be expensive. Neither sampling protocol nor production scoring has been changed upstream.
