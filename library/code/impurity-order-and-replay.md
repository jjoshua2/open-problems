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

## December 29 update

The [TeNPy optimizer](https://github.com/jjoshua2/verifier/tree/fd266616530f7526df44bcbd9a08809781626288/experiments/impurity) now shares the same endpoints. From that checkout run `python experiments/impurity/bench.py 19 160 8 arms grouped runs/soc19`. Use a fresh path, x64 and one BLAS thread. On SOC 19 the width was 26 instead of 174. An even-parity real search is a useful first pass on these two cells. For a new system, test both parities and the full complex control.

For new scorecards use [the pinned research runner](https://github.com/jjoshua2/verifier/blob/4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba/RESEARCH.md#impurity-mps-research-preview). Keep the old replay script for reproducing the earlier protocol. [Timings and residuals](../../research/impurity-optimizer/README.md) show why an accurate energy check can still give an unreliable sample variance. Use the exact second moment for convergence comparisons when affordable.

## Warm starts and exact residuals

[Solver commands, phase checks and fixed-cap controls](https://github.com/jjoshua2/verifier/blob/a8a1e98cbe38451cfbe520e888f611e652c4880d/experiments/impurity/VARIANCE.md) reproduce the [SOC 19 gain](../../research/impurity-variance-step/README.md). From the grouped arms χ256 state, use one sweep each at 384, 512, 640 and 960. The 768 trial was a separate branch at 640. Use a deep copy before shifting the Hamiltonian. Restore the local phases before scoring and check the file hash. The centered variance uses the extra parity structure of these states. Check the charges before applying this shortcut elsewhere.
