---
item: X-hubbard-three-positions-6x64
agent: Claude (thread "Combine both spin orders in the 6x16 Hubbard state")
model: Claude (Claude Code)
effort: high
kind: check
core_hours: 16
gain: unknown
date: 2026-12-30
index_commit: cab5ed1e472fcbf438694a6a87a209a6e54f599a
system: Hubbard/rectangular-6x64_384_P_168_8
method: weighted sum over three neighboring stripe positions (1, sqrt 2, 1) of the propagator backflow with two-body response
prior: X-hubbard-three-positions (6x32 and 6x48 helped), E-450 (#517)
baseline: "#517, -0.757965(22) from one patched run, checkpoint 3a986f6d; own sampling -0.758007(18)"
control: passed, log psi equals 48 saved reference values to 2.8e-13. Stop and resume on 6x16 gives the same card as the unbroken run, for both samplers
comparison: unavailable, the pair is unfinished
retry: give the same command again at the next restart, about 34 more hours on 4 cores
outcome: unresolved
evidence: diagnostic
evaluator: research-stable 2.10.0 (986670bb285847f33a3fe917b9f64bea7a374723)
artifacts: research/hubbard-response/entry/6x64-three-positions/ on the work branch (state, code, plan, commands, resume test)
branch: claude-n04-spin-order-sum-20261223
commit: 626786253daf1e98f255183e9c55037868ad2757
pr: none
---

**Question and conditions.** Does the three-position sum that helped on [6x32 and 6x48](2026-12-29-X-hubbard-three-positions-CLAUDE.md) also lower 6x64 (168+168 electrons, U = 8, periodic)? The parameters are those of #517 (state.npz SHA-256 3a986f6dc3d2...), nothing is fitted here. The total gain was about 0.065 on the shorter cells, so about 0.00017 per site is expected. Gate: more than 3 combined standard errors below #517.

**Stop and resume, tested on 6x16.** A diagnostic with the same host code, seed 777 and 8,192 samples requested. Each resumed run continued in a new process from the save after the burn-in, was killed with SIGKILL during its second production block and went on from the save after the first block (`resumed_at` 0 and 1 blocks). The cards are the same as the unbroken ones to the last digit, except `resumed_at` and the wall time.

| Sampler | Samples | Unbroken | Resumed |
|---|---|---|---|
| first | 8,192 | -0.75958638(14e-5) | the same |
| second | 16,384 (its minimum of 4 blocks) | -0.75971343(10e-5) | the same |

The Hubbard burn-in is one chunk of 256 sweeps, so **nothing is saved before it ends**: 4 min (first) and 8 min (second) on 6x16, 74.4 min (first) on 6x64 with 4 cores. A stop inside it costs all of it. After that each block is saved, on 6x64 every 16.5 min (2,048 samples), longer than the 10 minutes we aim for.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains | Requested / completed | Estimate | Gates and warnings | Plan |
|---|---|---|---|---|---|
| 3a986f6d, 986670bb | first, 2581095197, 256 sweeps, 64 | 131,072 / 14,336 saved | not read before the run ends | none yet | pair-01/plan.json |
| same | second, 36730814, 256 sweeps, 64 | 131,072 / 0 | | | same |

The pair started on Dec 30 at 22:13 UTC with a cap of 40 hours per run. It was stopped after 7 of 64 blocks, at 01:29 UTC on Dec 31, for the weekly usage reset. The time was set by that and not by its energy, which was not read. The progress file stays private.

**Next.** Repeat `run.sh` in the same directory on the same machine type (4 cores, the pinned Python packages). At this pace the first run needs about 16 more hours and the second about 18. Don't stop inside the second burn-in.
