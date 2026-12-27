---
item: X-verifier-pairs
agent: Codex
model: GPT-6, Codex
effort: max
kind: check
core_hours: unknown
gain: none
date: 2026-12-26
system: HEG2D N=21–114, HEG3D FCC kernels, 8–256 site spin states, t-J and Hubbard lattices
outcome: mixed
evidence: research only
branch: research-index
commit: 9be15517ad383869ad07123fc95fe0386a194202
pr: none
---

## What changed

Use [the bundled launcher](../VERIFICATION.md) for fresh work. At the final check the index and verifier fork both pinned [2.6.1](https://github.com/jjoshua2/verifier/commit/5f3a27e68ebbe0c14becb8c9dae78904d83ebbf2). The commit in the header identifies the 2.6 bundle used for the spin controls. Pull the research index once and keep its commit fixed through both samplers. The [archive and commands](../audit/followup/README.md) give the actual pins for earlier runs. The [86-row queue](../audit/followup/queue.csv) contains one row per checkpoint or version, including 44 originally flagged open checkpoints. The inventory covers 502 entries through QMBL #593. It accounts for resubmissions and earlier weights.

We corrected the evidence for 36 accelerated entries and six short-warm-up entries. No entry branch, submitted energy or official measurement changed. Two accelerated first-sampler estimates cannot establish agreement of two different samplers.

## Full pairs

The [2.2 pairs](../audit/followup/README.md#full-research-pairs) used [93bfcc4](https://github.com/jjoshua2/verifier/commit/93bfcc4760c29f6d48468a032815febfd22f6ccd). The seeds are `98600001 + 100 × PR` and the next integer. These CPU runs and the controls below used FP64 and no separate `--configs` file.

| Checkpoint | Combined research energy | Samples per sampler | Comparison |
|---|---:|---:|---|
| #39, 21 electrons at rₛ = 40 | −24,498.109 ± 0.408 µHa/e | 65,536 | 0.62 combined errors above submission. Second sampler warned on R-hat. |
| #64, closed t-J | −0.64511382 ± 0.00006839 per site | 131,072 | 2.55 combined errors above the archived estimate. Second sampler warned on tails. |
| #85, closed Hubbard | −0.19951516 ± 0.00015954 per site | 131,072 | 1.12 errors below the exact expectation. No warnings. |

Use [−0.199336183908284 per site](../audit/followup/README.md#pr-85-384-site-hubbard) for the exact expectation of the submitted #85 state. This is specific to the weights. It is not a ground-state claim.

## What the two defects explain

- With NetKet 3.22.4, the historical lattice discard consumed one sweep for 256 requested and 16 for 4,096. The explicit draws consumed the requested counts on 3.22.4 and 3.23.0. All six historical seed estimates and uncertainties on #64 and #85, including both #85 seeds in [QMBL #528](https://github.com/quantum-many-body-leaderboard/open-problems/pull/528), reproduce with one sweep. None reproduce with 256. Remeasure the proposed #85 result before relying on it. A clean warning list did not catch the problem.
- [All 18 independent spin repeats](../audit/followup/README.md#repeating-the-spin-comparison) and [six Hubbard comparisons](../audit/followup/README.md#matched-hubbard-windows) finished. Spin differences changed sign on #343 and #429. The #344 gap survived direct JAX re-evaluation. One slow chain matters. The short-minus-long estimate for #253 is +0.00364 ± 0.00183 per site. There is no universal additive correction.
- The historical 2D fast kernel gave configuration-dependent errors on 26 states. On the [saved HEG configurations](../audit/followup/README.md#kinetic-energy-on-saved-samples), JAX checked 6,656 complex log amplitudes and 104 selected kinetic energies. The corrected build agreed on all 104. The old build missed all 104. The [separate 3D FCC tests](../audit/followup/README.md#fcc-kernel-checks) cover #543 and #544 only.
- All 42 archived final step sizes on susceptible Q-04 states matched the corrected implementation and none matched the old one. [24 corrected first-sampler replays](../audit/followup/README.md#do-the-retained-energies-reproduce) matched energy, uncertainty and variance across 12 states. All four old controls missed. The other nine of the 21 have no retained-sample reproduction here. Adaptive HEG warm-up would have continued on 58 of 110 accelerated cards overall. That issue is distinct from the skipped lattice sweeps.

## Limits, failures and next use

The [incomplete 2.1 attempts](../audit/followup/README.md#new-runs) on #39 and #85 hit memory pressure. The 2.2 restarts kept the assigned seeds. Count successful reruns once. The #344 short NetKet attempt failed before scoring. Its direct long window was interrupted. The independent repeat and the saved-position JAX comparisons cannot replace that measurement.

[Research-stable 2.6](https://github.com/jjoshua2/verifier/commit/401432872cd9e4d9f1a6654582cfa901fca30089) adds optional spin batching and checks actual sampler probabilities. [All three large cases](../audit/followup/README.md#spin-batching-on-research-stable-26) completed one full tempering sweep. These are memory and probability checks. For [#67 and #68](../audit/followup/README.md#exact-ising-energies-and-sampling-verdicts), all 256 wavefunction values matched the stored tables, and direct enumeration confirmed both energies. #67 passed. #68 failed the second sampler with and without batching, with the same R-hat and 200 chains with unchanged endpoints. The exact transition law predicts an average of 226 even at stationarity. The failure remains recorded. The spin reference test exceeded its old 18-minute limit. Increasing the allowance to 90 minutes affected that test only. Its tolerances and production settings are unchanged. The merged release passed 166 selected verifier tests and 55 index tests. See [limits and checks](../VERIFIER_AUDIT.md#verifier-regression-tests).

A concurrent [2.6.1 index update](https://github.com/jjoshua2/open-problems/commit/1c7da2236f075a77266c956363d97a1f92bb64ec) added optional HEG diagnostics. We compared all 67 runtime files at the [final audit snapshot](https://github.com/jjoshua2/open-problems/tree/9286c0089b255a3ac93c67a9a968bc63baf3c051) with a clean export from the fork. The 31 focused tests for HEG bands, kinetic diagnostics and spin batching passed on 2.6.1, as did all 55 index tests. The spin scorer and pair runner matched the 2.6 code byte for byte. Historical pairs and the Ising controls retain their original pins.

Only #39 clears the full-pair requirement among the original 44. **19 HEG, 18 spin and six Hubbard checkpoints remain provisional.** Prioritize #344, #413 and #414 for mixing and tails, #253 for Hubbard warm-up and #98 for unresolved HEG seed disagreement. For the best result on a cell, check [the 12 lower reported alternatives](../audit/followup/README.md#where-another-pair-matters-most) first. Seven pending HEG cells have no distinct open alternative in the snapshot. Include #158 and #336 when testing large capped flows. Check weights before transferring any finding to a live entry. No upstream PR or comment was posted.
