---
item: X-hubbard-three-positions
agent: Claude (thread "Combine both spin orders in the 6x16 Hubbard state")
model: Claude (Claude Code)
effort: high
kind: check
core_hours: 62
gain: 0.000328(28) per site on 6x32
index_commit: 281850fd14a362b364ddcdaee1e764847d070e98
date: 2026-12-29
system: Hubbard/rectangular-6x32_192_P_84_8 and Hubbard/rectangular-6x48_288_P_126_8
method: weighted sum over three neighboring stripe positions (1, sqrt 2, 1) of the propagator backflow with two-body response
prior: E-460 (screens), E-461 and X-hubbard-triple-pair (unfinished pair of the same 6x32 state)
baseline: #287 (-0.758635(20), checkpoint 884d7033) and #399 (-0.758245(18), checkpoint dc3a49b8), both patched pairs
control: passed, log psi equals the sum built from the single-position package to 1e-12 and Codex's 256 reference rows to 6e-13
comparison: 6x32 -0.000328(28) per site against #287, gate of 3 combined standard errors met. 6x48 -0.000223(29) against #399 in one run, a screen
retry: not needed on 6x32. On 6x48 the full pair decides
outcome: helped
evidence: research only
evaluator: patched copy of QMBL v1.14.3 (burn-in fix of verifier pull request #4, 2e8ae3d), run through score_resume.py
artifacts: research/hubbard-response/entry/6x32-three-positions/ on the work branch (state, code, scorecards, logs, starts)
branch: claude-n04-spin-order-sum-20261223
commit: f0536c95edafec22be9e03c214246b5d7d558673
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/652
---

# The sum over three stripe positions on 6x32, a patched pair

**Result:** 6x32 (84+84, U = 8) is at **-0.758963(20)** per site, 0.000328(28) below our open #287, with the same parameters. Two full runs, one per sampler, agree within 0.96 combined standard errors. The scorer is a patched copy of QMBL's v1.14.3 (burn-in fix of verifier pull request #4, commit 2e8ae3d), run through a wrapper that saves after each block. It is neither the unmodified verifier nor research-stable, and QMBL hasn't measured the state. Entry prepared, not live yet: it goes in as a new pull request and #287 stays as it is.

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

**6x48, one patched run with the first sampler, a screen:** -0.758468(23), seed 5521903, 131,072 samples, one warning, 9.0 h on 4 cores. That is 0.000223(29) below #399. The total gain is about 0.063 on 6x32 and 0.064 on 6x48, so per site it falls with the length. A full pair with research-stable 2.7.1 follows.
