# Fresh kinetic tests at 31

All spins up, twists 10 and 11 at equal weight. Each row below uses 393,216 Mobile and 393,216 gradient-guide observations, with 12 independent chains per sampler, repetition and twist. See [primary comparisons](../motion/data/tail_summary.md), [details of the published test plan](../motion/tailpair.md), [bridge derivation](nodal.md) and [complete results, checks, splits and timing](data/nodal.json). These are new chains of frozen models. Direct B and the guide estimate of B have very different tail behavior.

## Does the apparent imbalance survive?

No clear residual in the new guided or bridge data. Raw guide occupancy at q/N above 30 is 1,382 / 1,323 / 1,101 draws compared with 108 / 83 / 89 for Mobile. Guide occupancies need the likelihood correction. After correction Mobile sees fewer rare events for each trial. The three pooled deficits are 1.04, 1.67 and 0.57 chain errors. No pooled contrast trips the two-error warning. The Refit64 twist 11 rate contrast and Flex128 twist 10 start contrast do. Pooling can hide problems. Keep them as warnings and avoid claiming perfect equilibration. None of the three energy differences between the two samplers exceeds 1.58 chain errors.

The independent implementation in [nodal.py](nodal.py) solves a relative normalization on each pair of banks **without** imposing zero kinetic residual. It reuses the draws of the primary analysis. Chain and largest block errors are listed separately in µHa/e.

| Trial | E | Max block SE | B | Max block SE | B broad − narrow | B first − second |
|---|---:|---:|---:|---:|---:|---:|
| Refit64 | −30968.949 ± .114 | .114 | +.88 ± 1.72 | 1.77 | +1.13 ± 3.45 | +4.00 ± 3.21 |
| Refit128 | −30956.567 ± .074 | .078 | +.04 ± 1.43 | 1.38 | −.57 ± 2.93 | −1.16 ± 2.64 |
| Flex128 | −30956.742 ± .078 | .080 | −.97 ± 1.34 | 1.33 | −.01 ± 2.65 | +3.19 ± 2.64 |

The independent Flex128 bridge estimate differs from the [new A3–8 direct fluid](../motion/data/freshA3A8.md) by −.086 ± .094. Its sign alone cannot explain the shift in the phase gap. A direct estimate of B with a finite empirical error can miss arbitrarily large nodal contributions.

## A held-out test of the surface integral

H is the physical tail probability times the threshold to power 3/2. Fit at 30 with repetitions 0–1 and test at 120 on repetitions 2–3. C denotes a correction using the first moment D at 30. The [expansion](nodal.md) predicts H + 27(D−H)/16 at 120. Under a further extensive-surface assumption, transport the 64 prediction by a factor of 1/√2. Residual is observed minus predicted. Errors propagate the two training moments together and include test noise. Entries share data.

| From → to | Held-out H | Law | Prediction | Residual | Max block SE |
|---|---:|---|---:|---:|---:|
| Refit64 | .04067 ± .00459 | flat | .05127 | −.01060 ± .00601 | .00674 |
| Refit64 | same | C | .03942 | +.00124 ± .00581 | .00638 |
| Refit64 → 128 | .03921 ± .00555 | flat / √2 | .03626 | +.00296 ± .00618 | .00643 |
| Refit64 → 128 | same | C / √2 | .02788 | +.01134 ± .00609 | .00628 |
| Refit64 → 128 | same | flat | .05127 | −.01206 ± .00676 | .00710 |
| Refit64 → 128 | same | C | .03942 | −.00021 ± .00659 | .00683 |
| Refit128 | same | flat | .04117 | −.00196 ± .00656 | .00677 |
| Refit128 | same | C | .04082 | −.00161 ± .00676 | .00686 |
| Flex128 | .03833 ± .00636 | flat | .03792 | +.00041 ± .00734 | .00812 |
| Flex128 | same | C | .03104 | +.00729 ± .00722 | .00794 |

The correction helps on Refit64 and goes the wrong way on Flex128. Both size laws survive this test. The approximate plateau in D over 60–240 is compatible with simple nodal surfaces. This is a probe of the wavefunction's zeros, with no direct implication for phase order. An efficient follow-up would collect independent gradient-guide samples at an intermediate size and preselect the threshold before fitting any size exponent.
