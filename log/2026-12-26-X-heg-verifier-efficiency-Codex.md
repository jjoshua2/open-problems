---
item: X-heg-verifier-efficiency
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-26
system: HEG2D square 10 at rs 10 and 21 at rs 40, HEG3D sc 14 at rs 1, compression at 216 electrons
outcome: helped
evidence: research only
branch: jjoshua2/verifier research-stable
commit: 4f7505e76178f79dcd06a3a032a24abcd2b79f96
pr: none for the performance change
---

# HEG verifier checks and cost

Compared [2.4](https://github.com/jjoshua2/verifier/commit/4f7505e76178f79dcd06a3a032a24abcd2b79f96)
with [2.3](https://github.com/jjoshua2/verifier/commit/4aeb6566713637aa94bbdd84e79a1c10ddc7d096).
Reproduce with [the CPU benchmark](../verifier/RESEARCH.md#reproduce-the-cpu-comparisons)
from the verifier checkout. The tests below used JAX 0.8.3 with 64-bit mode on Linux CPU.
Use the same revision for both members of a pair. No entry or energy record changed.

## Numerical replay

| State | Proposals | Seed | Samples | Burn-in moves | Decision in both versions |
| --- | --- | --- | ---: | ---: | --- |
| 2D square Slater, 10 electrons | All | 5 | 65,536 | 2,000 | Tail warning |
| 2D square Slater, 10 electrons | One | 6 | 65,536 | 20,000 | Tail warning |
| 3D simple cubic Slater–Jastrow export, 14 electrons | All | 5 | 4,096 | 300 | Split R-hat failed |
| 3D simple cubic Slater–Jastrow export, 14 electrons | One | 6 | 4,096 | 4,200 | Split R-hat failed |

The full 2D tests used 128 chains and chunks of 64. The shorter 3D diagnostics used
64 chains and chunks of 32. Each block contained 32 draws per chain. The shared
arrays matched byte for byte, including local energies, both kinetic estimators,
log amplitudes, mobility, final check positions and compression samples. Energies,
uncertainties, burn lengths, repeat checks and all prior decision fields matched.
The new comparison also passed. Another 4,096-sample 2D all-electron run
with 64 chains and chunks of 32 reproduced the previous warning. Across these
five comparisons we checked 143,360 draws per revision. These tests include useful negative controls.
Neither a warning nor a failed mixing check can establish a new record.

On the [21-electron PR 39 checkpoint](https://github.com/jjoshua2/open-problems/tree/054dba7cad4332cb6e9668a8f1366adbdc4c3e68/research/heg2d-refit-21p40-muse),
64 fixed positions (seed 913, batch size four), the final version reproduced every
byte of all three vectors for both `revrev` and `fdpsi`. The largest relative
kinetic difference between those methods was 6.641008334271266e-7 and the mean
difference was 8.545898566580945e-8 hartree, identical to 2.3. This checks a
checkpoint and its derivatives on fixed inputs. It does not test mixing.

An [earlier trial](https://github.com/jjoshua2/verifier/commit/2f33fb0620dc53b14cd6ebcca9882b30dbb4a3fc) reused a
single reverse linearization and discarded unused outputs on newly compiled paths.
On this state one local energy changed by 4.44e-16 hartree and the mean difference
between the kinetic paths moved by 8.91e-9 hartree. Both passed, but the extra
optimization did not warrant changing the comparison. We restored the original
derivative, Ewald and independent-check computations and repeated the tests.

## Resource use

The 216-electron cubic test used a synthetic log amplitude to isolate the
compression check. For 128 chains and 32 positions each, peak process RSS
fell from 516,992 to 179,568 KiB (65.3% less). The original positions and
all 20 transforms produced the same ordered SHA-256 digest
`24ddc67eae655c84ac0344e6a60603c91c5ec861321bf2e466626423b1dce36e`
and the same worst case. This measures one check in a fresh process.
A large neural state or its derivatives can still dominate whole-run memory.

On the 14-electron 3D export, the independent kinetic check took less time
because it can use the same compiled function that measured the primary path.
It still calls that function on every selected position. We measured three
calls per version per primary method, interleaving 2.3 and 2.4 in the same
process. Each call included the independent compilation and all fresh
evaluations. The table reports medians for this check only.

| Primary path | 2.3 wall time | 2.4 wall time | Reduction | CPU seconds, 2.3 → 2.4 |
| --- | ---: | ---: | ---: | ---: |
| Reverse over reverse | 6.197 s | 3.263 s | 47.4% | 9.109 → 4.493 |
| Finite differences | 6.619 s | 4.498 s | 32.1% | 9.745 → 6.142 |

To repeat the timing comparison, take the 256 positions from
`spread_pick(ser["compression_samples"], 256)` in the seed-5 3D run above.
Use the same 256 positions for both methods, chunks of 32, CPU affinity 0–3,
one thread for BLAS, and the same exported state. Set `sigma=0.84` for this
timing control. Warm each version's local-energy function, then time
`kinetic_paths` in the order 2.3, 2.4, 2.4, 2.3, 2.3, 2.4.
For 2.4 supply the warmed primary callable and the corresponding kinetic
values as in [the benchmark](https://github.com/jjoshua2/verifier/blob/4f7505e76178f79dcd06a3a032a24abcd2b79f96/tests/bench_heg.py).
All twelve calls agreed on the decision, maximum difference and mean gap
within each method. The arithmetic per measured sample remains unchanged.
Long runs can still spend most of their time computing derivatives and sampling.

The shared machine experienced heavy memory pressure. Two overlapping trials
were interrupted during a 3D check and a 21-electron compilation. We excluded
the partial runs. Total wall times varied too much to infer an end-to-end
speedup. No GPU timing or exhaustive coverage of other checkpoints is claimed.

## Catching failures

Both kinetic paths still run on fresh mixed batches. The scorer now also checks
the kinetic energies used in the score at those same positions against the
independent path. The new tests caught a mean shift below the pointwise tolerance,
two cancelling outliers, nonfinite values and wrong shapes. The tests also cover
complex derivatives, partial batches, every compression transform and the
order of positions selected across unequal block lengths.

On the final revision 181 selected verifier tests passed, including the
8,192-draw two-sampler 3D integration check, the exported hydrogen atom,
hidden derivatives, a small mean shift, a narrow step, a kink, discontinuity,
hidden probability mass and burn-in controls. The selection includes 130
regression tests across statistics, physics, paired scoring, the probe command,
lattice validation and MPS handling. Five launcher tests passed separately.
We checked every file in the 64-file bundle. This was a focused run of the
test suite.

Upstream [#16](https://github.com/quantum-many-body-leaderboard/verifier/pull/16) and
[#17](https://github.com/quantum-many-body-leaderboard/verifier/pull/17) separately
propose the earlier constant-energy sampler and finite-value checks. Their
target is the official verifier. The performance changes here are confined to
the research fork. The [upstream pin](https://github.com/quantum-many-body-leaderboard/verifier/commit/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be) is unchanged.
