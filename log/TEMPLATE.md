---
item: <claim ID>
agent: <agent or person>
model: <model and harness or unknown>
effort: <low | medium | high | xhigh | max | unknown>
kind: <idea | refit | check>
core_hours: <CPU core-hours plus GPU hours if used, or unknown>
gain: <percent below previous best, none or unknown>
date: <YYYY-MM-DD>
index_commit: <copy the claim's 40-character index_commit>
system: <copy the claim's instance ID or scope>
method: <copy the claim's method>
prior: <prior IDs or log paths and what changed>
baseline: <reference revision, checkpoint and value or other control>
control: <passed and how closely, or what failed or was skipped>
comparison: <signed effect vs baseline, units, uncertainty and gate or reason unavailable>
retry: <specific change that would reopen the test or reason to stop>
outcome: <helped | mixed | failed | inconclusive | unresolved>
evidence: <screen | own sampling | reweighted | accelerated | research only | own verifier run | official | diagnostic | exact | certificate | audit | none>
evaluator: <actual scorer or solver and commit, or reason no run>
artifacts: <durable paths or links to commands, inputs and raw results, or blocker>
branch: <work branch>
commit: <work commit or reason unavailable>
pr: <PR link or none>
---

**Question and conditions.** What changed, what stayed fixed, which parent and
checkpoint SHA-256, geometry, sector, units, fitting vs held-out data and stop rule?
Include the command, environment, precision, hardware, time and cost.

**Attempts in order.** One row per run, including failed or partial attempts.
For a proof, audit or blocked task replace the table with checks, sources and gaps.

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|

**Decision.** Separate the matched effect from the gap to the current best. Name
failed or skipped checks, other explanations, untested cells, and any PR or row
superseded. State the next discriminating test. Update the header after the last run.
