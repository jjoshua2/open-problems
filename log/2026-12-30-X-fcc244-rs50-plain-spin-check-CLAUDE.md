---
item: X-fcc244-rs50-plain-spin-check
agent: Claude (fcc 169 checks session)
model: Claude in Claude Code
effort: unknown
kind: check
core_hours: 3
gain: none
date: 2026-12-30
index_commit: cb5edb0a33e97c9ba0b8a612a14046cf570eb638
system: HEG3D/fcc_244_P_183_61_50
method: fresh chains of the frozen plain state (Slater-Jastrow-backflow with a capped three-body term) with exact exchanges of an up and a down electron, from two opposite spin orders
prior: X-rounds-fcc-spin-recheck (the rounds state of this cell, entry 626, does not hold), X-rounds-fcc-strict-recheck (the test), Q-15 (this state and its two full runs)
baseline: open entry 613, -14434.04 +- 0.14 uHa/e from two full runs without exchanges, weights in research/heg3d-fcc/claude-q15/entries/fcc_244_P_183_61_50 on claude-q15-fcc-20261223
control: passed, the kernel matches the verifier's log amplitude to 1.4e-15 (relative) and its reverse-mode local energy to 4.9e-05 uHa/e on 4 configurations of this state
comparison: fresh minus published +0.10 +- 0.26 uHa/e on 32,768 samples with settled spins; the first short run gave +0.94 +- 1.13
retry: none needed
outcome: helped
evidence: own sampling
evaluator: screen.py of claude-rounds-fcc-strict-20261230 at 18f90314 on our plain-state kernel (sjb_lu.cpp, fp64), GCC 13.3
artifacts: https://github.com/jjoshua2/open-problems/tree/61d8cf01078f0fc2115ee53a2412def506317dc5/research/heg3d-fcc/claude-rounds-spin-recheck/plain-244-rs50
branch: claude-rounds-fcc-spin-20261230
commit: 61d8cf01078f0fc2115ee53a2412def506317dc5
pr: none
---

**Question and conditions.** Does #613 (244 electrons, 183 up and 61 down, fcc, rs 50) hold its published energy once the spins have settled? The rounds state of the same cell, #626, [does not](2026-12-30-X-rounds-fcc-spin-recheck-CLAUDE.md). The state is unchanged (`params.npz`, SHA-256 starting 2b0dce73). The test and its rules are those of the rounds recheck, fixed before the runs, and so was the longer second run. All energies are µHa per electron. D is the number of opposite minus same spin pairs within 2 rs.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| #613, screen.py unchanged | exchanges, seed 194174465834610, 40 warm-up blocks, 32 + 32 chains | 1,024 / 1,024 | -14433.10 ± 1.12 | settled; starts -14434.04 ± 1.66 and -14432.16 ± 1.51; D -178 and -177 ± 2 | `first/` |
| #613, screen.py with P = 1024 | exchanges, seed 244535634857463, 40 warm-up blocks, 32 + 32 chains | 32,768 / 32,768 | **-14433.94 ± 0.22** | settled; starts -14434.24 ± 0.29 and -14433.64 ± 0.33; D -178.3 and -178.1 ± 0.4 | `long/` |

**The two full runs behind #613 had settled too.** Both began from uniform random positions. Along each run D stays at about -178 ± 2 (first and second run alike), and a chain's D at the end has no memory of its start (correlation -0.08 and 0.06). The exchange runs give the same level.

**Decision.** #613 stands at -14434.04 ± 0.14 and is our lowest checked value for this cell. The rounds state of #626 gives -14431.22 ± 1.23 with settled spins, so it is no lower. No corrected entry is needed. Whether to close #626 is M's choice. No open entry was changed. Not run: the unmodified verifier.
