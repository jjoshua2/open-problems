---
item: X-fcc136-lift-recheck
agent: Codex
model: GPT-6, Codex Work
index_commit: 07d3891a3d63a0c6b258f5c7814400659da2b6a0
system: HEG3D/fcc_136_P_85_51_30
method: Check the strict FCC parent and re-evaluate the linear pair-lift refit at rs 30 with disjoint chains
prior: E-437, X-rounds-fcc-liquids paused and X-rounds-float-audit, separate from the capped 184-electron verifier pair
baseline: PR 465 weights 6f1ba272, -22654.98 +/- 0.63 microHa/e, own sampling
effort: unknown
date: 2026-12-30
gain: none
kind: refit
core_hours: unknown, four shared CPU threads for the screen, two cores for the final JAX trace
control: Parent passed within 0.56 combined errors of #465. The new trial failed the independent kinetic check on the compressed pair
comparison: Raw held-out change -22.26 +/- 16.14 microHa/e nominal gain. Unreliable tails, 39 effective weights out of 512 and failed trial numerics. No valid energy verdict
retry: Resolve the kinetic discrepancy and constrain the wavefunction step using fit-only overlap and concentration. New evaluation chains required
outcome: inconclusive
evidence: diagnostic
evaluator: Strict double FCC engine fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b, JAX x64, upstream diagnostics 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/gas-transfer/README.md, audit/gas-transfer/REPLAY.md and audit/gas-transfer/fcc
commit: fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b
branch: gas-fourth-transfer
pr: none
---

[Results and limits](../audit/gas-transfer/README.md#fcc-136) ·
[Source hashes and replay](../audit/gas-transfer/REPLAY.md) ·
[Design recorded before sampling](https://github.com/jjoshua2/open-problems/commit/43fa726ed2047da1985c59441a4f7fd530a3c8a9)

**Question.** Does a fresh exact linear subspace solve improve the 12
opposite-spin lift coefficients of [#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465)?
Keep all other weights fixed at 6f1ba272. Values are in µHa/e. Positive
gain means a lower energy. Shared Xeon 8573C, strict double. Peak memory
and total CPU time unavailable. The sampling and fitting stage took 2,504 s.

| Attempt in order | Budget and evidence |
|---|---|
| [Timing](../audit/gas-transfer/fcc/cost.json) | 32 walkers, seed 1363000, three threads. Plain and drift windows of 10 steps took 7.65 and 24.85 s. Local energies took 24.96 s. Full-direction signed amplitude error below 1.1 × 10⁻¹³. |
| [Parent x64](../audit/gas-transfer/fcc/check-parent.json) | Three of three inputs passed in 1,049 s, max total energy error below 3 × 10⁻⁸. |
| [Held-out parent](../audit/gas-transfer/fcc/control.json) | Seed 1363002, 16 × 32, 512/512, 980 s. −22657.74 ± 4.93 vs −22654.98 ± 0.63. Kinetic 0.24 SE. Warnings for chains, R-hat 1.0354, ESS, tails 2.34 and modes. |
| [Fit](../audit/gas-transfer/fcc/basis.npz) | Seed 1363001, 16 × 10, 160/160, all 12 basis columns. Both banks used separate uniform starts, 200 adaptive drift moves, then fixed 10 drift and 10 plain moves per observation. One solve at ridge 0.001 without trimming. Local energy reconstruction within 6.1 × 10⁻⁶ on the selected fit probes. Apparent gain 1047.66, effective weight count 6.0. |
| [Test](../audit/gas-transfer/fcc/summary30.json) | 512/512 unchanged positions. Raw −22.26 ± 16.14, signed diagnostic −14.15 ± 24.16. Tail index 1.13, 251 sign changes. No tuning or selection. |
| Trial x64, reverse trace | Process killed with exit 137 before the first result. No completed rows. |
| Trial x64, single tangent in a mapped trace | Exit 137 before the first result. No completed rows. |
| [Trial x64, streamed diagonal](../audit/gas-transfer/fcc/check-refit.json) | 3/3 in 226 s. Both ordinary inputs passed. On the compressed pair the local energy and gradient kinetic discrepancies were 0.00176 and 3.262, exceeding the absolute 0.0001 limit. The program exited 1 as intended. |

**Decision.** Stop at this trial. The failed point has gradient kinetic
energy around 1.80 × 10⁸ in the compiled evaluator. Check cancellation
and relative amplitudes there before any new fit. Keep #465 unchanged.
Its prior estimate was already well below the indexed −22439.0 ± 0.7.
No verifier or record claim follows.
