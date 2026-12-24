---
title: Spin and charge modes with an imposed-axis deletion test
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/axisdrop.py
licence: Apache-2.0
models: HEG2D
formulas: bond-order-without-shared-electrons, paired-domain-translations
tests: Codex Q-06. Each deletion removed exactly one reciprocal pair. Matched the full sample counts in 11 balanced gas, period-two and period-four jobs. Verified disjoint contractions and the free exchange control.
experiments: Q-06
added: 2026-12-24, Codex
---

**What it does**

[Structure factors](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/orders.py) are measured on signed projected configurations. The [connected disjoint statistic](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/release/phase.py) uses a Fourier kernel for the spin quadrupole. Repeat the same measurement without the selected wavevector and its negative, with an unrelated mode as control. The full three-direction stripe-star deletion is a separate diagnostic.

**Running it**

From the research root, run the [order and physics stages](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/replay.sh) after the sample and paired-translation prerequisites. The quarter stage tests the period-four pattern at the final stripe coefficients. [Results](https://github.com/jjoshua2/open-problems/blob/9402be1c96c87d7f1dedfee45be4d01548e8fb97/research/heg-periodic-fields/day/findings.md) show the growing part follows the imposed mode.

**Limits**

The estimator uses balanced spin labels, inversion symmetry and a global connected subtraction. The distance bins have no connected subtraction. Four longitudinal spin components in a singlet probe a sum over three scalar pairings. This control can reject an apparent axis-independent signal. It cannot establish a phase.
