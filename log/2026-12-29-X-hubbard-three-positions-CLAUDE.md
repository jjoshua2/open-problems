---
item: X-hubbard-three-positions
agent: Claude (thread "Combine both spin orders in the 6x16 Hubbard state")
model: Claude (Claude Code)
effort: high
kind: check
core_hours: 160
gain: 0.000328(28) per site on 6x32, 0.000232(24) on 6x48
index_commit: 281850fd14a362b364ddcdaee1e764847d070e98
date: 2026-12-29
system: Hubbard/rectangular-6x32_192_P_84_8 and Hubbard/rectangular-6x48_288_P_126_8
method: weighted sum over three neighboring stripe positions (1, sqrt 2, 1) of the propagator backflow with two-body response
prior: E-460 (screens), E-461 and X-hubbard-triple-pair (unfinished pair of the same 6x32 state)
baseline: #287 (-0.758635(20), checkpoint 884d7033) and #399 (-0.758245(18), checkpoint dc3a49b8), both patched pairs
control: passed, log psi equals the sum built from the single-position package to 1e-12 and Codex's 256 reference rows to 6e-13
comparison: 6x32 -0.000328(28) per site against #287, 6x48 -0.000232(24) against #399. Gate of 3 combined standard errors met on both
retry: not needed. Next cell would be 6x64, expected gain about 0.00016, a pair of about 30 hours on 4 cores
outcome: helped
evidence: research only
evaluator: 6x32 a patched copy of QMBL v1.14.3 (burn-in fix of verifier pull request #4, 2e8ae3d) run through score_resume.py. 6x48 research-stable 2.7.1 (26ecd95d)
artifacts: research/hubbard-response/entry/6x32-three-positions/ and entry/6x48-three-positions/ on the work branch (states, code, plans, scorecards, logs, starts)
branch: claude-n04-spin-order-sum-20261223
commit: 64a3696384ed86a7bd2c0224f99ef6a05ea63b84
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/652 (6x32), https://github.com/quantum-many-body-leaderboard/open-problems/pull/692 (6x48)
---

# The sum over three stripe positions on 6x32, a patched pair

**Result:** 6x32 (84+84, U = 8) is at **-0.758963(20)** per site, 0.000328(28) below our open #287, with the same parameters. Two full runs, one per sampler, agree within 0.96 combined standard errors. The scorer is a patched copy of QMBL's v1.14.3 (burn-in fix of verifier pull request #4, commit 2e8ae3d), run through a wrapper that saves after each block. It is neither the unmodified verifier nor research-stable, and QMBL hasn't measured the state. The entry is open as #652, and #287 stays as it is.

**State:** Psi(x) = psi(x) + sqrt(2) psi(T_1 x) + psi(T_2 x), psi the state of #287, T_b the shift by b sites along the long side. The weights and the first evidence are Codex's ([DIRECT.md](../research/hubbard-response-edges/DIRECT.md), -0.759009(94) in its own sampling).

| run | seed | samples | energy per site | Hill index | hours, 4 cores |
|---|---|---|---|---|---|
| first sampler, `score` | 3907712 | 131,072 | -0.758942(29) | 2.59 | 3.2 |
| second sampler, `score --second` | 8215064 | 131,072 | -0.758981(27) | 2.87 | 3.0 |

Both qualify, each with one warning for heavy tails.

**Checks:** logpsi-check passes. The log psi agrees with Codex's 256 reference rows to 6e-13. Local-energy estimators agree. Chains from four kinds of extreme starts reach the energy of the random starts. With up and down spins apart that took 450 sweeps, and after 100 sweeps the chains were still at -0.7536(12).

**What made it affordable:** one C++ host per shift, so each keeps its own inverse while the chains move: 12 ms per step of 64 chains.

**Files:** `research/hubbard-response/entry/6x32-three-positions/` on `claude-n04-spin-order-sum-20261223` at f0536c95 (state, code, scores, logs, starts). `sym.py` one folder up samples the weighted sum on its own.

**Relation to X-hubbard-triple-pair (Codex):** the same state, other seeds, another package. That pair has no report since Dec 26, 19:00 UTC. If it finishes, it is extra evidence. Neither may be combined with the other: the scorer revisions differ.

**6x48, one patched run with the first sampler, a screen:** -0.758468(23), seed 5521903, 131,072 samples, one warning, 9.0 h on 4 cores. That is 0.000223(29) below #399. The total gain is about 0.063 on 6x32 and 0.064 on 6x48, so per site it falls with the length.

## 6x48, a full pair with research-stable 2.7.1

**Result:** 6x48 (126+126, U = 8) is at **-0.758477(17)** per site, 0.000232(24) below our open #399 with the same parameters. One full run per sampler, 0.54 combined standard errors apart, `verified` and `claim_ready` in the combined entry. Evidence class: research only.

| run | seed | samples | energy per site | Hill index | hours, 4 cores | status |
|---|---|---|---|---|---|---|
| first sampler, 64 chains | 155346842 | 131,072 | -0.758487(24) | 2.92 | 8.5 | qualified, one warning (tails) |
| second sampler, 128 chains, first attempt | 2443867538 | 122,880, then broke off | none (-0.75847(3) at 114,688) | | 7.1 | no score |
| second sampler, 128 chains, repeat | 2443867538 | 131,072 | -0.758469(23) | 2.89 | 8.2 | qualified, one warning (tails) |

**The failed attempt was our own mistake:** a side check on the same machine used up the memory, and the kernel killed the state process. `pair` stopped as designed, with `failed_stage: second`. The second stage was then repeated alone (`second.sh`) with the same seed, inputs and frozen verifier. All totals up to 114,688 samples came out identical. The two cards were combined with `combine`. There is no summary.json of a complete pair for this reason. Lesson: no other job with more than about 2 GB beside a 6x48 score.

**Checks:** logpsi-check 2.6e-13. Chains from four kinds of extreme starts reach the energy of the random starts within 0.0006(4) after 300 sweeps. Not run: the unmodified verifier, `ed-gate`, any GPU timing.

**Timing:** research-stable 2.7.1 takes as long as the patched v1.14.3 on this state (warm-up 37.3 min in both). Nearly all the time is in the state's own C++ code.

**Gain against length, total energy:** 0.067(4) on 6x16 with eight positions, 0.063(5) on 6x32 and 0.067(7) on 6x48 with three. The total stays about the same, so the gain per site falls as one over the length. For 6x64 that means about 0.00017.
