---
item: X-heg-fd-accuracy
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown (CPU only, three timed scales took 364.4 wall seconds total, no production pair)
gain: none
date: 2026-12-29
index_commit: 7f29a5f36444b250d97473107c9f37c1a36f413b
system: HEG2D/square_114_P_57_57_30 with independent 2D and 3D controls
method: Check finite-difference cancellation, step size and bounded-memory kinetic validation
prior: X-heg-kernel-timing, X-heg-verifier-efficiency, X-verifier-270-rollout
baseline: verifier 26ecd95 and frozen HEG checkpoint at 6d7eb07 with 16 recorded and four crowded configurations
control: passed archived derivative comparison within 1.17e-11 Ha and 30 smaller collector outputs identical to 2.7.1
comparison: maximum errors fell 12.5x and 41.2x but five of twenty rows failed the strict screen, deterministic configurations without a sampling SE
retry: freeze scales and test disjoint states including 3D and near nodes before proposing a default change
outcome: mixed
evidence: diagnostic
evaluator: verifier 26ecd95 archive, local fourth-order prototype before version bump, 2.7.2 comparator and collector
artifacts: audit/heg-reference/README.md, audit/heg-reference/kinetic.json, audit/heg-reference/screen-prototype.json
branch: research-heg-validation and heg-accuracy-index
commit: ada6888ea87cd5bcda24b7ca9c01c42775845916
pr: https://github.com/jjoshua2/verifier/pull/9
---

**Question.** Can we improve independent replay accuracy and bound wasted work without changing complete scores? See the [inputs, hashes, measurements and commands](../audit/heg-reference/README.md). CPU JAX x64 with one BLAS thread. Archived timing used four cores. The frozen state has parameter SHA-256 `79a58f890c8f8bf092bfe17b2cd6ab25719d7010b3c304906a1b7cb92f9d0cc5`. No optimization, new entry or leaderboard measurement.

| Attempt | Scope | Result and decision |
|---|---|---|
| Audit the two timing loops | 16 archived inputs | Reverse-mode and compiled energies agree within 9.95e−14 Ha. Repeated log amplitudes exclude part of an actual sampler step. Pair hours remain projections. |
| D(h) | 20/20, 135.37 s | Reproduced the ordinary maximum of 3.207e−6 Ha. Crowded maximum 1.814e−5. |
| D(4h) | 20/20, 106.92 s | Ordinary maximum 2.969e−7, crowded 3.163e−4. Reject a uniform step increase. |
| D(8h) | 20/20, 122.11 s | Ordinary maximum 4.314e−7, crowded 1.264e−3. |
| Additional D(2h) | Stopped after the three complete scales | No estimate. Omitted the remaining exploratory sweep. |
| Combine D(4h) and D(8h) | Same 20 inputs | [Raw vectors](../audit/heg-reference/kinetic.json). Ordinary maximum 2.561e−7 and crowded 4.403e−7. Reuse of these configurations limits generalization. |
| CLI diagnostic | 20/20, chunk 4, no sampling | [Strict failure](../audit/heg-reference/screen-prototype.json). Five kinetic mismatches on reanalysis. Amplitude and phase pass. Keep the direct derivative replay. |
| Small square collector | 2D, all moves, revrev, seed 1325, 8 chains, 50 burn, thin 5, block 8, chunk 9 | 829 requested, 832 collected on each version. |
| Small fcc collector | 3D, one move, fdpsi, seed 8951, 8 chains, 50 burn, thin 5, block 11, chunk 9 | 829 requested, 880 collected on each version. All 30 fields across both controls matched bitwise. |
| Regression checks | Collector, comparator, pair, HEG and research tests | 150 passed with an opt-in full Hubbard case skipped. Nine focused comparisons passed after the reporting change, including overflow and incorrect-row guards. |

**Decision.** Ship earlier timeout and nonfinite exits, reduced gate storage and opt-in diagnostics. No change to production derivatives, tolerances or sampler independence. Check the accelerated backend separately on fresh real transitions and include the cost of final checks. No sampled variance result or large 3D speed measurement here.

**Planning addendum.** The [per-score calculation](../audit/heg-reference/README.md#can-both-scores-fit) uses the same archived timings and the actual 50-move burn increments. With a compiled first path and the original second derivative calculation the second score alone projects to 18.05 hours. At minimum burn its local energy cost must drop from 0.895 to below 0.1232 s/sample to fit the default clock, even before other overhead. This is arithmetic on the same evidence, with no new experiment or score.
