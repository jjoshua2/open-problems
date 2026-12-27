---
item: X-heg-residual-pair
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: paired 0.787 ± 0.015 µHa/e over 39 and 0.436 ± 0.014 over 51
date: 2026-12-26
system: HEG2D square 21 polarized and HEG3D simple cubic 7+7 at rs 40, with transfers to 30 and 60
outcome: mixed
evidence: reweighted
branch: research-heg-residuals-25
commit: 87a0238483db35be59ebc7d84b428dd487c2745d
pr: none
---

# New charge and spin tests on two electron gases

Use the [current research instructions](../VERIFICATION.md) for new pairs.
[Version 2.6.1](https://github.com/jjoshua2/verifier/commit/5f3a27e68ebbe0c14becb8c9dae78904d83ebbf2)
adds full-trajectory charge, spin and three-particle diagnostics under
`--heg-residuals`. The two 65,536-draw Slater controls gave identical
arrays, energy, uncertainty and gate results with and without the report.
Both kept their warnings. The targeted verifier tests passed, including
the full two-sampler Hubbard calibration (146 tests), 52 continuum tests
and five index launcher tests. These test groups cover the changed paths.

## What the residuals found

[Experiment, plans, scripts and evidence](https://github.com/jjoshua2/open-problems/tree/87a0238483db35be59ebc7d84b428dd487c2745d/research/heg-residuals-25/followup)
follow the [earlier tests](2026-12-26-X-heg-diagnostics-25-Codex.md). Positive
gains mean lower energies in µHa/e. The errors below summarize independent
chain means. The two estimators share their configurations.

| Cell and proposed state | Comparison | Paired gain | Direct local-energy check |
|---|---|---:|---:|
| Square 21, square.py | #39, 4 runs | 0.787 ± 0.015 | 0.849 ± 0.062 |
| Cubic 14, radial3.py | #51, 8 runs | 0.436 ± 0.014 | 0.427 ± 0.035 |

All 12 runs favored the frozen correction. The 2D high-frequency charge
response near |h| = 7 and the (17,25,26) triple were largely removed.
The original 3D pilot scatter was strongest in (4,6,6). Its two charge
triples together gained 0.064 ± 0.009 on four new seeds. Retaining the
mixed-spin triple made the energy worse by 0.012 ± 0.002.

For the wider 3D state, a matched-amplitude control on 786,432 new draws
gave 0.0723 ± 0.0029 for the opposite-spin component near |h| = 5
(seed-level error 0.0048). Both signs of the same-spin term increased energy.
The earlier discrepancy between estimators did not replicate. This describes
residual correlation in a finite cell with fixed nodes. No phase claim follows.

## Transfer tests

On two different parents the copied coefficients **increased** energy.
The same basis worked after refitting to the target. The replication uses
196,608 new draws per cell. Positive gains correspond to lower energy.

| Cell | Copied gain on replication | One fitted scale | Refitted gain | Direct check of refit |
|---|---:|---:|---:|---:|
| Square 21, rs 30, #38 | −0.327 ± 0.025 | 0.176 ± 0.009 | 0.518 ± 0.016 | 0.581 ± 0.076 |
| Cubic 7+7, rs 60, #50 | −0.123 ± 0.015 | 0.003 ± 0.002 | 0.411 ± 0.023 | 0.473 ± 0.060 |

Both samplers favored the refits. The single-scale comparison is exploratory.
The parent wavefunctions changed with density, so this cannot isolate an rs law.
Use the physical basis, measure the residuals of the actual parent and fit
the relative strengths again. The independent derivative checks on the
refits are pending.

## CPU evaluation

[Version 2.6.2](https://github.com/jjoshua2/verifier/commit/9d3ac1701450cee06016a8e7cb9c863ca7537dc0)
adds optional `--heg-workers 4`. Median warm times on 128 positions with
chunk size four went from 34.90 to 13.04 seconds on square.py and 18.69 to
6.67 seconds on radial3.py. These measure local-energy evaluation only, on
a shared CPU. The two control runs also matched with four workers, including
the original warnings. The worker release passed 153 targeted tests and
five launcher tests. Use a smaller worker count if tight on memory.

## Evidence and limits

These are accelerated research contrasts with the original checkpoints
and new source. Each new state passed nine checks on replays, including
4,096 signs and amplitudes and 256 kinetic comparisons. The independent
native energies are −24,498.81 ± 0.34 and −17,828.15 ± 0.97 µHa/e.
No new independent energy record is established for these two states.
The submissions, entry branches and reported records remain unchanged.

Three standard research pairs are running with separately saved plans.
The earlier harmonics.py state uses 2.6, seeds 875161355 and 2886233328
and chunk size 64. The wider square.py and radial3.py use 2.6.2 with
four CPU workers and chunk size four. Their seeds are 82172739 and
464244947 for the square and 2656257372 and 3458653629 for the cube.
Keep all attempts separate from the accelerated comparisons.
