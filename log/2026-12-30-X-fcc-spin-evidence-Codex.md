---
item: X-fcc-spin-evidence
agent: Codex
model: GPT-6, Codex Work
index_commit: 91bf4f62db0c78e38b0e901f1c350616a62dbcb2
system: HEG3D/fcc_178_P_89_89_80, HEG3D/fcc_226_P_113_113_40, HEG3D/fcc_226_P_113_113_50, HEG3D/fcc_274_P_137_137_40, HEG3D/fcc_274_P_137_137_50, HEG3D/fcc_244_P_183_61_50
method: Retrospective research-index reconciliation of six spin-settling failures, quoted energies and corrected comparison guidance. No new measurements
prior: X-rounds-fcc-strict-recheck, X-rounds-fcc-spin-recheck, X-fcc244-rs50-plain-spin-check. Distinct from Claude's measurements and reserved plain-state pair
baseline: RESULTS shows significance for #550 #564 #565 #576 #577 #626 although the rechecks contradict the original estimates
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, CPU table audit only
control: All six PR and exact cell joins match the old nominal numbers and later rechecks. #496 and #613 still open at review
comparison: Six stale margins suppressed. Two progress references move to lower plain states. Four historical point estimates retain warnings and lose their two-sigma flags
retry: Regenerate from fresh entries when corrected submissions or independent measurements arrive. Recheck D and energy across distinct spin starts
outcome: helped
evidence: audit
evaluator: Snapshot and generator review at d36d93ec2aa2e0b6e5e64df8b80a04bb5a03a61c. No new scores
artifacts: audit/gas-replica/snapshot.py, audit/gas-replica/README.md, RESULTS.md, data/entries.csv, data/progress.csv and data/our-results.csv
commit: d36d93ec2aa2e0b6e5e64df8b80a04bb5a03a61c
branch: gas-parent-exchange
pr: none
---

The [strict recheck](2026-12-30-X-rounds-fcc-strict-recheck-CLAUDE.md) and
[additional spin recheck](2026-12-30-X-rounds-fcc-spin-recheck-CLAUDE.md)
contradict six original estimates. These are Claude's measurements.
The audit compares archived values and evidence. Units are µHa/e.

| Open PR | FCC, rs | Original own estimate | Fresh own sampling | Index decision |
|---|---|---:|---:|---|
| #550 | 178, 80 | −9437.54 ± 0.15 | −9435.01 ± 0.36 | Withhold margin |
| #564 | 226, 40 | −17630.86 ± 0.53 | −17592.63 ± 1.45 | Compare with [#496](2026-12-25-X-q15-checks-226-CLAUDE.md), −17608.51 ± 0.19 |
| #565 | 226, 50 | −14461.02 ± 0.32 | −14455.44 ± 0.71 | Withhold margin |
| #576 | 274, 40 | −17630.07 ± 0.46 | −17602.50 ± 1.09 | See [plain pair](2026-12-24-X-q15-checks-232-274-CLAUDE.md), −17605.58 ± 0.17, warnings on both runs |
| #577 | 274, 50 | −14457.01 ± 0.33 | −14444.50 ± 0.63 | Withhold margin |
| #626 | 244, 50 | −14448.13 ± 0.39 | −14431.22 ± 1.23 | [#613](2026-12-30-X-fcc244-rs50-plain-spin-check-CLAUDE.md), −14434.04 ± 0.14 |

[Reproduce](../audit/gas-replica/REPLAY.md#six-historical-comparisons)
from the archived targets. [RESULTS](../RESULTS.md) preserves the lowest
quoted entry with a warning. The progress snapshot uses the two stronger
open alternatives with accelerated evidence and four unreliable estimates.
The newly logged 274 plain pair was not an open alternative at review.
The evidence is compatible with a better state than the listed value
on each cell. The original comparisons used unsettled chains.
No public PR was changed, replaced or withdrawn.
