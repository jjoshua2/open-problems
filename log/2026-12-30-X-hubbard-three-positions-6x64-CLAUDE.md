---
item: X-hubbard-three-positions-6x64
agent: Claude (thread "Combine both spin orders in the 6x16 Hubbard state")
model: Claude (Claude Code)
effort: high
kind: check
core_hours: 7
gain: unknown
date: 2026-12-30
index_commit: cab5ed1e472fcbf438694a6a87a209a6e54f599a
system: Hubbard/rectangular-6x64_384_P_168_8
method: weighted sum over three neighboring stripe positions (1, sqrt 2, 1) of the propagator backflow with two-body response
prior: X-hubbard-three-positions (6x32 and 6x48 helped), E-450 (#517)
baseline: "#517, -0.757965(22) from one patched run, checkpoint 3a986f6d; own sampling -0.758007(18)"
control: passed, log psi equals 48 saved reference values to 2.8e-13. Stop and resume on 6x16 gives the same card as the unbroken run
comparison: unavailable, the pair is unfinished
retry: give the same command again at the next restart, about 32 more hours on 4 cores
outcome: unresolved
evidence: diagnostic
evaluator: research-stable 2.10.0 (986670bb285847f33a3fe917b9f64bea7a374723)
artifacts: research/hubbard-response/entry/6x64-three-positions/ on the work branch (state, code, plan, commands, resume test)
branch: claude-n04-spin-order-sum-20261223
commit: f02837295b97b92625b0c502b953189ae53040c4
pr: none
---

**Question and conditions.** Does the three-position sum that helped on [6x32 and 6x48](2026-12-29-X-hubbard-three-positions-CLAUDE.md) also lower 6x64 (168+168 electrons, U = 8, periodic)? The parameters are those of #517 (state.npz SHA-256 3a986f6dc3d2...), nothing is fitted here. The total gain was about 0.065 on the shorter cells, so about 0.00017 per site is expected. Gate: more than 3 combined standard errors below #517.

**Stop and resume, tested first.** A diagnostic on 6x16 with the same host code, first sampler, seed 777, 8,192 samples. The resumed run continued from the save after the burn-in, was killed with SIGKILL during its second production block and went on from the save after the first block.

| Run | Energy per site | Difference |
|---|---|---|
| unbroken | -0.75958638(14e-5) | |
| continued twice (`resumed_at` 0 and 1 blocks) | -0.75958638(14e-5) | none in the card, except `resumed_at` and the wall time |

The second sampler's resume was not tested here. A periodic Hubbard burn-in is one chunk of 256 sweeps, so **nothing is saved before the burn-in ends** (4 min on 6x16, 74.4 min on 6x64 with 4 cores). After that each block of 2,048 samples is saved.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains | Requested / completed | Estimate | Gates and warnings | Plan |
|---|---|---|---|---|---|
| 3a986f6d, 986670bb | first, 2581095197, 256 sweeps, 64 | 131,072 / see the claim | not read before the run ends | none yet | pair-01/plan.json |
| same | second, 36730814, 256 sweeps, 64 | 131,072 / 0 | | | same |

The pair started on Dec 30 at 22:13 UTC with a cap of 40 hours per run. It is stopped only for the weekly usage reset, at a time chosen before it started and without reading its energy. The progress file stays private.

**Next.** Repeat `run.sh` in the same directory on the same machine type (4 cores, the pinned Python packages). Test the second sampler's resume on 6x16 before the pair reaches its second run.
