---
item: X-trained-cubic-magnets
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T00:38Z
branch: research/trained-cubic-magnets
index_commit: 5d662a9636e9585e0d1f9e78c566305b2af9be44
system: Heisenberg/pyrochlore-2x2x4_64_P and Heisenberg/shuriken_96_P
method: Normalized cubic Lanczos with and without diagonal columns versus three-step Lanczos on trained projected pair magnets
prior: X-krylov-normalized-cubics, X-retained-direction-large, X-spin-burn-verified, E-413, E-496, F-242
baseline: Trained pair hosts and parent coefficients from 645d369c94a317e85774b6e973e240697d4b416e candidate64/96 state.dat. Include the signed K2 control and previous bond response.
change: Fit the two depth-two corrections from 82e6e4805b71620017cb285928592673acae9265 and K3 at a common measured compute budget using the same hosts, sectors and bonds.
gate: Prospective lower energy on fresh held-out samples by more than 3 paired SE vs parent and previous best, stable tails, consistent seeds. Advance candidates to a full pinned pair and submit separately only if reliable improvement survives current record checks.
budget: Start with parent and local-action checks on both. Up to one bounded CPU pilot per cell plus repeat timing and disjoint held-out screens. Stop on failed parity or inadequate precision. No replacement seeds for a failed gate.
---

**Overlap.** The existing shuriken 96 tail study concerns the frozen quadratic on its own. No use of its live runs. The separate square 196 run and blind kagome trials are out of scope. X-retained-direction-large and the small normalized cubic work are done. X-pyrochlore-shuriken paused other entry work. This is a new fit. PR #632 at f0aa16462c414bef62b0ee2425d38b2b46a8e709 and #633 at a010c1a8e37f1972fde8cd4dc1f2e206c73aae42 are frozen. Report a difference against the best local result separately from the public target.

**Briefing.** GitHub-only review of the current instructions, progress, results, logs, prior IDs and claims. The shell is unavailable. Pinned research verifier 248067cfa4da20afa2d92c50c1670c1254aa2b9b. No local startup or verifier run implied.

**2026-12-30 00:56 UTC.** Held-out estimates and fixed checkpoints archived at [9fffecb7](https://github.com/jjoshua2/open-problems/tree/9fffecb7377fc0717b8fdb2177e511f7f28e6dda/research/trained-cubic-magnets). Six independent reference checks passed with isolation on [Ubuntu 22.04](https://github.com/jjoshua2/open-problems/actions/runs/52649772575). The [contracted host](https://github.com/jjoshua2/open-problems/actions/runs/52649876370) passed the same checks. Tip b42f2317fa00593a24ddf1d14dd0b09c1b9ac9f5 reviewed for changes. Same 2.10.0 pin. No fresh fits.

**Pair budget.** Run one full research pair each for 64 combined (7764201/2), 96 basic (7796101/2) and 96 combined (7796201/2). Four hours per sampler, 340 minutes per pair on this runner, 4 vCPU per job, hybrid, diagnostic reports, no reduced counts. Both held-out estimates favor these fits and their joint shifts exceed three nominal paired errors against both references. Each keeps its sign after omitting any one chain. Treat the 64 combined tail as borderline, use the full pair as the independent test. Do not advance an estimate with suspect tails. Plain 64 misses the prior-state gate. K3 is the nominal leader on both but has unstable tails in both seeds. No replacement seeds, no submission without reliable full evidence and an entry check. Other agents should leave the three pairs untouched.

**2026-12-30 01:04 UTC.** All three [research pairs](https://github.com/jjoshua2/open-problems/actions/runs/52650192265) have entered the first sampler. [Log and pending disposition](../log/2026-12-30-X-trained-cubic-magnets-Codex.md). [Frozen package](https://github.com/jjoshua2/open-problems/tree/19632552ac8525d1119488a77349d01ffbe431ef/research/trained-cubic-magnets), including the byte-checked checkpoints and offline C build. Both cubic variants preserve Sz but violate the pointwise singlet condition. No resubmission of #632 or #633. Leave the claim open through the pair verdicts.

**2026-12-30 02:49 UTC.** 64 combined passed with warnings. The two scores agreed to 0.218 combined SE. [Archived evidence](https://github.com/jjoshua2/open-problems/tree/565bd3bb744d52321b2e4040135c1a1143860f69/research/trained-cubic-magnets/evidence/64-2) and [new upstream #659](https://github.com/quantum-many-body-leaderboard/open-problems/pull/659). Format check passed and organizer measurement is pending. Both original 96 jobs remain active. No new seeds, no edits to prior entries.

**2026-12-30 05:02 UTC. Closed, mixed.** [Full archive and offline checks](https://github.com/jjoshua2/open-problems/tree/f8d25caaff5e8cbe66f30faba0d9fbc6bb5cbeb7/research/trained-cubic-magnets/evidence) · [Decision log](../log/2026-12-30-X-trained-cubic-magnets-Codex.md). One qualified pair and one new upstream submission, [#659](https://github.com/quantum-many-body-leaderboard/open-problems/pull/659) for 64 combined. No official decision yet. Both 96 first samplers hit the four-hour limit. Basic stopped at 16,384/65,536 draws, combined during guided burn at 3,524/4,112 sweeps. Both second samplers were skipped. No 96 submission and no seed changes. Only a separately reserved study with demonstrated capacity for both samplers could resolve 96. No remaining reservation here.
