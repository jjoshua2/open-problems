---
item: X-j1j2-sq196-06-tailsafe
agent: Hubbard
model: Claude Opus 5.6
effort: medium
kind: refit
core_hours: 2.0
gain: none
date: 2026-12-28
index_commit: 481eb56c88fa2beaf7e82315a1516025292d2a63
system: J1J2/square_196_P_0.6
method: tail-safe variants of the two-step Lanczos state, denominator floor, lower POLY, and tanh-capped Lanczos factor
prior: X-j1j2-sq196-frust-cpu. Checkpoints two_0.6_bc11.npz and refit_0.6_bc11.npz on hubbard-x-j1j2-sq196-frust-20261228.
baseline: listed -0.476780 per site, S.S. Parent state is the two-step Lanczos checkpoint from X-j1j2-sq196-frust-cpu. No matched control was reproduced.
control: not passed. The parent two-step state was the starting point, but its direct seed 22 was unusable, so it is not a passed control. research-stable 2.6 was not modified and was not used as a measurement.
comparison: vs listed -0.476780, S.S per site. Cleanest variant POLY 0.70 on two_0.6, four seeds pooled -0.476846(53), -66 µ (-1.24 SE), inside 3 SE. Seeds 33 and 44 had Hill below 2. Floor c > 0 and tanh caps ended above listed, about -0.471 to -0.475. Parent comparison: the earlier reweighted two-step estimate -0.477220(41) and direct seed 11 -0.477068(63) had more headroom, but unreliable tails.
retry: Reopen with a better base state rather than more patches of the Lanczos correction, and require Hill >= 2 on both seeds with stored and random starts. Do not treat the pooled POLY 0.70 screen as a record. A short upstream rehearsal was not run because no variant cleared listed by more than 3 SE on both seeds with clean tails.
outcome: inconclusive
evidence: screen
evaluator: own C++/Python VMC sampler, including local pair_tail.cpp / libpair_tail.so. research-stable 2.6 was not modified. No verify.py pair and no upstream v1.14.3 rehearsal.
artifacts: https://github.com/jjoshua2/open-problems/tree/b9a55124c8cb70bab2ff854e853edef1a0736845/research/x-j1j2-sq196-frust/runs/tail ; claim commit https://github.com/jjoshua2/open-problems/commit/1db5258a7896db47995e15fa608b7c4712193a0c ; log commit https://github.com/jjoshua2/open-problems/commit/cb21b8033
branch: hubbard-x-j1j2-sq196-frust-20261228
commit: b9a55124c8cb70bab2ff854e853edef1a0736845
pr: none
---

**Alignment note (2026-12-29).** This log was rewritten to `log/TEMPLATE.md` under the current AGENTS.md. No physics was rerun. Energies below are solver estimates / screens from our own C++/Python VMC samplers, not research measurements: no `verify.py pair` and no upstream v1.14.3 rehearsal was run. Bond-list and local-energy comparisons with research-stable 2.6 (`jjoshua2/verifier@401432872cd9`) are implementation diagnostics only. `index_commit` `481eb56c88fa2beaf7e82315a1516025292d2a63` is the first parent of the claim commit 1db5258a7896db47995e15fa608b7c4712193a0c, i.e. the research-index head immediately before that claim was added; it was not recorded at claim time.

**Label.** Outcome stays `inconclusive`. No variant was both tail-safe on both seeds and more than 3 SE below listed. The declared failure, every tail-safe variant losing the margin or still showing heavy tails, is a screen result without a passed control, so it is not `failed`. Evidence: old `own sampling` recorded as `screen` (solver estimate / screen).

**Question and conditions.** Can the two-step Lanczos state on J1J2/square_196_P_0.6 be made tail-safe while keeping most of the earlier 290 to 440 µ/site headroom below listed -0.476780? Success was a tail-safe variant more than 3 SE below listed on both seeds with Hill >= 2 (sqrt n and 1%), stored and random starts, var/N under about 0.01, and no spikes. Each screen used 32 chains, half stored and half random starts, 60 or 80 samples per chain. Exact completed sample counts, burn-in and precision were not recorded beyond that. Cost 2.0 core-hours. CPU. With the cap unset and the floor at 0, libpair_tail.so matches libpair.so to 2.9e-9.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| Floor c = 0.05, 0.10, 0.20, 0.40 at POLY 0.85 | 32 chains, half stored and half random, 60 or 80 samples per chain, burn not recorded | completed | about -0.471 to -0.473. S.S per site | above listed. var/N 0.10 to 0.18. Hill below 2. The floor removes the sign of F, about 2% of samples have F < 0, and produces high-energy outliers | runs/tail/fl05_two_*.log, fl10, fl20, fl40 |
| POLY 0.70 on two_0.6 | seeds 11, 22, 33, 44, 32 chains | 4 / 4 | seed 11 -0.476896(105), seed 22 -0.476853(105), seed 33 -0.476856(109), seed 44 -0.476779(109), pooled -0.476846(53) | Hill 2.95/2.97, 2.56/2.69, 1.80/1.79, 1.94/2.19. var/N 0.0028 and 0.0029 on seeds 11 and 22. Pooled 66 µ/site and 1.24 SE below listed | p70_two_s11.log, p70_two_s22.log, p70_two_s33.log, p70_two_s44.log |
| POLY 0.60 | seeds 11 and 22 | 2 / 2 | seed 11 -0.476813(116), seed 22 -0.476462(162) | seed 11 Hill 2.62/2.37. seed 22 above listed | p60_two_s11.log, p60_two_s22.log |
| POLY 0.50 | seed 11 | 1 recorded | seed 11 -0.476261(113) | above listed. Hill 2.43/2.82 | p50_two_s11.log |
| POLY 0.75 | seeds 11 and 33 | 2 recorded | seed 11 -0.476792(94), seed 33 -0.477001(85) | seed 11 Hill 1.97/2.23. seed 33 Hill 2.45/2.35 | p75_two_s11.log, p75_two_s33.log |
| POLY 0.80 | seed 11 | 1 recorded | seed 11 -0.477049(87) | Hill 2.42/1.94 | p80_two_s11.log |
| Tanh caps 0.3 to 1.0 | seed 11, and seed 22 for cap 0.90 at POLY 0.85 | completed | seed 11 energies -0.4738 to -0.4753. Cap 0.90 at POLY 0.85, seed 22, frozen chain dropped: -0.474879(132) | above listed. Seed 22 Hill 2.02/2.46 | th03, th06, th10, th90 logs |
| Refit checkpoint at POLY 0.70 | seeds 11 and 22 | 2 / 2 | seed 11 -0.477043(97), seed 22 -0.476411(256) | Hill 1.98/1.91 and 1.35/1.67 | p70_ref_s11.log, p70_ref_s22.log |
| Upstream v1.14.3 rehearsal | not run | 0 | none | no variant cleared listed by more than 3 SE on both seeds with clean tails. Nothing packaged | none |

Seed 22 has one random-start chain frozen for the whole measurement (acceptance 0, host log\|det f\| = -231.7 against about -172 when thermalized). It is a near-node of the host reached only from that random start. Where it appears, the numbers above drop that chain.

**Decision.** Parent/control comparison: the unregularized two-step state had more apparent headroom, but its direct sampling was not reliable, so it is not a passed control. Gap to the best listed entry: the cleanest tail-safe screen, POLY 0.70 pooled -0.476846(53), is only 1.24 SE below listed -0.476780, and two of four seeds have Hill below 2. Floors and tanh caps lose the margin. Outcome remains inconclusive. Next test: a better base state, then a fresh research pair only if both seeds have clean tails and the margin exceeds 3 SE. No PR was opened.
