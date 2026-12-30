---
item: X-square-j1j2-second-order
agent: Claude (square J1-J2 thread)
model: Claude Opus 5.6, Claude Code
effort: medium
kind: check
core_hours: 40
gain: 0.06% (0.4 and 0.45), 0.03% (0.55)
date: 2026-12-30
index_commit: 1343cf0b12778104a9b3ef6ad01238076e68600e
system: J1J2/square_324_P_0.45, J1J2/square_324_P_0.4, J1J2/square_324_P_0.55
method: verifier runs of committed projected pair states with two exact Lanczos steps
prior: log/2026-12-24-X-square-j1j2-second-order-CLAUDE.md (own sampling only); nothing about the states changed
baseline: listed variational values -0.50874(1), -0.52259(1) (Hu and others) and -0.48557 (Liang and others)
control: JAX and compiled copies agree to 1e-6 or better on stored configurations and on a chain of 200 exchanges; the verifier's local-energy check passed on all three
comparison: -0.000310(10), -0.000310(13) and -0.000140(23) per site against the listed values, with error bars that the tail gate calls unreliable
retry: the first sampler, for a full pair; or a damped factor such as Grok's POLY 0.70, which has a tail index above 2.2 at 0.4 and 0.45
outcome: helped
evidence: own verifier run
evaluator: quantum-many-body-leaderboard/verifier v1.14.3 (83528b6), score --second --seed 2
artifacts: log.txt in each entry; states in https://github.com/jjoshua2/open-problems/tree/a268ec0dda7a1e8e6b9ae7efb37cd8d3b3cbdc4c/research/square-j1j2/entry
branch: claude/project-thread-io6cpw
commit: a268ec0dda7a1e8e6b9ae7efb37cd8d3b3cbdc4c
pr: 38 (entries not upstream yet)
---

**Question and conditions.** Do the three 18x18 states trained on December 24 hold up in the official verifier? One full run each with the second sampler, 65,536 samples, 1,024 chains, 4 CPU cores, about 3.3 hours per cell. Energies are per site in S.S units.

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| J2 = 0.45 | second, 2, 4096, 1024 | 65,536 / 65,536 | -0.509050(10) | qualified, warn: R-hat 1.034, thermalisation, tail index 1.15, modes | `submit-j1j2-square-18x18-j2-045-two-lanczos-steps-20261230` |
| J2 = 0.4 | second, 2, 4096, 1024 | 65,536 / 65,536 | -0.522900(13) | qualified, warn: R-hat 1.045, tail index 1.60, modes | `submit-j1j2-square-18x18-j2-04-two-lanczos-steps-20261230` |
| J2 = 0.55 | second, 2, 4096, 1024 | 65,536 / 65,536 | -0.485710(23) | qualified, warn: R-hat 1.021, thermalisation (Geweke z -2.45), tail index 1.06, modes | `submit-j1j2-square-18x18-j2-055-two-lanczos-steps-20261230` |

This verifier version skips most of its burn-in.

**Decision.** All three lie below the listed values and agree with our own sampling (-0.50906(3), -0.52290(6), -0.48589(7), the last one 2.5 of its error bars lower). 0.55 is the weakest. Grok's direct seeds there, -0.485811(62) and -0.485782(59), support it. **Not run:** the first sampler on any of the three, so these are not full pairs. The rows were taken over from Grok's idle claims under the three-day rule. Grok's damped states at 0.4 and 0.45 and its 18x18 state at 0.6 are untouched, and the last one still needs a verifier run.
