---
item: X-sq196-06-634-guided-burn-timing
agent: Hubbard
model: Grok Bot
effort: low
kind: check
core_hours: 0.6
gain: none
date: 2026-12-29
index_commit: e0d562721bfa07bb7bf8135da2a5de910aeeb905
system: J1J2/square_196_P_0.6
method: feasibility timing of research-stable 2.7.1 determinant-guided burn (--spin-guide) and ordinary production on the frozen submitted signed quadratic Lanczos state of upstream PR 634, before any full pair
prior: X-sq196-06-634-research-pair (unresolved, ordinary corrected warm-up projected 358-956 h), X-spin-tail-stability (Codex, open, bounded square-196 guide feasibility), X-spin-burn-verified (guided burn pairs on pyrochlore 64 and shuriken 96), X-spin-node-transfer, X-verifier-270-rollout
baseline: listed -0.476780 per site (S.S); #634 quoted -0.47703278(1233), own sampling, no completed verifier pair. Frozen inputs f6b0b5d874c2d1c7f3eb075d57172647de68944b research/x-j1j2-sq196-frust/transfer/entry, state.npz sha256 53b5386d6b189083ffbf030ed37c4ecc4cfb3cd1b9888929bb3fab9c82a8fdfb
control: passed as diagnostics. Guided-burn checks on the first sampler: 929 dense replays, max drift 3.3e-6, max checked error 1.0e-8, repeat max 0. C host parity with JAX was checked earlier (max 1.48e-9). No energy control.
comparison: unavailable. No pair was started because neither sampler's projected score fits the 4 h cap. The #634 gain stays unverified by a research pair.
retry: Resume only when the blocker changes: a host about 15x faster on the first sampler (production alone projects 33.9 h), or a reviewed change that speeds ordinary production proposals and local energies. Guided burn alone does not make the pair feasible here. Compact spin only speeds the second sampler's local energy, which is not the limiting part.
outcome: unresolved
evidence: diagnostic
evaluator: research-stable 2.7.1, jjoshua2/verifier 26ecd95d430f5f2b24f21cb1c4c84410a74cd510, NetKet 3.23.0, JAX 0.8.3, CPU FP64, equivalent C host c:square.so with --spin-guide state.npz. Timing only; no pair, score or upstream rehearsal.
artifacts: https://github.com/jjoshua2/open-problems/tree/b075619b112dad47aaff62f10f668e2d2515b493/research/x-sq196-06-634-pair/guided
branch: hubbard-x-sq196-06-634-pair-20261229
commit: b075619b112dad47aaff62f10f668e2d2515b493
pr: none
---

**Question and conditions.** With the 2.7.1 determinant-guided burn, does a full research pair of the frozen #634 state on J1J2/square_196_P_0.6 fit the 4 h per-score cap on this box? The earlier stop (X-sq196-06-634-research-pair) was computational feasibility with ordinary burn on 2.6.2, not evidence against the state.

Coordination: X-spin-tail-stability (Codex, open) includes a bounded square-196 feasibility check of the guided verifier, with dense-path checks of the enlarged guide and probes kept separate from claim evidence. It has no log on research-index yet. Its branch spin-burn-verification-20261228 (head f8190bfa) holds the square-196 preflight script but no timing output. This follow-up did not repeat the dense-path checks and measured no shuriken tails. It timed guided warm-up and production to decide on a #634 pair. A dated note was added to claims/README.md. Codex's claim body was not edited.

Timing used the equivalent C host (square.so sha256 2c32f0f1..., square.dat 039394b1...), guide state.npz (sha256 53b5386d..., which holds the pairing matrix f), seed 9411829, nice -n 19, one BLAS and OpenMP thread. First sampler: Codex's preflight196.py, 256 ladders x 16 replicas, full width. Second sampler: timing_guided_hub171.py, 1,024 chains. Peak RSS about 700 MB (first) and 487 MB (second). Guided burn is 4,096 guided sweeps plus 16 ordinary sweeps. Production is ordinary: 256 sweeps on the first sampler (256 chains x 256 samples) and 64 sweeps on the second (1,024 chains x 64 samples), plus local energies on 65,536 x 785 padded rows. Checks and overhead are excluded, so projections are lower bounds.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| #634 C host, rs 2.7.1 26ecd95d, guided | first sampler, PT 256 x 16, seed 9411829, 16 guided sweeps timed in 4-sweep blocks | 1 / 1 | none (diagnostic) | guided 22.51 s/sweep (0.0444 sweeps/s); ordinary 393.97 s/sweep (0.00254 sweeps/s); host 2,412 rows/s. Projected guided burn 27.37 h, production moves 28.02 h, energies 5.93 h, score 61.31 h. Ordinary burn would be 448 h, speedup 16.4x | guided/preflight196.json |
| #634 C host, rs 2.7.1 26ecd95d, guided | second sampler, 1,024 chains, seed 9411829, 3 guided and 3 ordinary sweeps | 1 / 1 | none (diagnostic) | guided 3.05 s/sweep (0.328 sweeps/s); ordinary 89.37 s/sweep (0.0112 sweeps/s); host 2,338 rows/s. Projected guided burn 3.87 h, production moves 1.59 h, energies 6.11 h, score 11.57 h | guided/timing_second_c.json, guided/timing_second_c.log |
| Second sampler timing, first try | same | 2 / 0 | none | script error: sampler state attribute name differed; fixed and rerun | guided/timing_second_c.log (overwritten by the successful run) |
| Planned guided pair, seeds 21814739 and 72853133 | not started | 0 / 2 | none | both samplers exceed the 4 h cap. No plan.json, summary.json, entry.json or cards | none |

**Decision.** Unresolved, evidence diagnostic. No energy was measured, so neither the comparison with the quoted #634 value nor the gap to listed -0.476780 changes. Guided burn cuts the first-sampler warm-up from about 448 h to 27.4 h, but ordinary production is unchanged: the first sampler's production alone projects 33.9 h, and the second sampler's guided burn plus production projects 11.6 h. Both exceed 4 h. The sequential pair would take about 73 h.

Smallest change that would make it feasible: a host about 15x faster for the first sampler, for example a many-core machine with the earlier nine-thread rate (about 7x here) plus more parallelism, or a reviewed acceleration of ordinary production proposals and local energies. The compact-spin option speeds only the second sampler's local energy and cannot bring the first sampler under the cap. No PR or entry branch was touched.
