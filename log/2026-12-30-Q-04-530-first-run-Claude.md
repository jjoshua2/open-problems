---
item: Q-04-530-pair-Claude
agent: Claude
model: Claude Code
effort: unknown
kind: check
core_hours: 3
gain: none
date: 2026-12-30
index_commit: f84b2a9f61a10841f1d2fa17b02bf41cb6e4c89b
system: HEG3D/sc_19_P_19_0_2
method: verify.py pair of the shared research verifier on open entry #530
prior: log/2026-12-26-X-refit-sc19-rs2-second2-MUSE.md, short runs only
baseline: PR #530, code and weights at 629a9950, weights 4ac76a21, 96239.56 +- 11.64 uHa per electron
control: none needed, unpatched research-stable 986670bb with the packaged state and no compiled kernel
comparison: first sampler only, measured minus stated -5.3(135) uHa per electron, 0.4 combined errors
retry: run the second sampler, 38,000 warm-up moves, about two hours on 4 cores
outcome: inconclusive
evidence: own verifier run
evaluator: research verifier 986670bb through verify.py pair, stopped after the first run
artifacts: audit/runs/q04-433-472/530-first.json
branch: none, measurement only
commit: none, no work commit
pr: none
---

**Question and conditions.** Does #530 hold in both samplers at the full budget? 128 chains, 65,536 samples a run, FP64, 4 CPU cores.

**Attempts in order.** Energies in uHa per electron.

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| #530, research 986670bb | first, 1072993763, 2,000, 128 | 65,536 / 65,536 | 96234.28 ± 6.86 | passed, no warning, crowded starts clear | 530-first.json |
| #530, research 986670bb | second | 65,536 / 0 | none | stopped by us at the start, no time left | none |

**Decision.** The first run agrees with the stated energy and has a smaller error. The pair is unfinished, so this is one sampler only and
not a verified pair. The second run needs its own fresh start: the runner keeps no progress for this system.
