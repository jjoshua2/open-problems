---
item: X-heg583-pair-reconcile
agent: Codex
model: GPT-6, Codex Work
index_commit: 3eae8a8341a67760b9f31d98dc9800bcffa3b21b
system: HEG3D/fcc_130_P_65_65_50
method: Retrospective scorecard and source reconciliation of open #583. Distinct from Q-15 and verifier implementation. Index only
prior: X-verifier-rounds-kernel reports a full spin-exchange pair while RESULTS says no verifier run
baseline: Open PR head 27d59f50, original -14478.17 +/- 0.30 microHa/e. Archived accelerated pair at verifier 8c6095d
effort: unknown
date: 2026-12-31
gain: none
kind: check
core_hours: unknown, local static audit only. The archived runs took about 3.8 and 8 hours on four shared cores
control: #583 metadata blob ce692b79 at 27d59f50 matches both packaged input hashes. First run without swaps failed thermalisation
comparison: Recomputed -14478.15959 +/- 0.08608 microHa/e from the two qualifying runs, 0.721 combined errors apart. Original -14478.17 +/- 0.30 remains the submission
retry: Keep the two protocols separate. Confirm pending verifier changes against both samplers before reusing the implementation on refits
outcome: helped
evidence: audit
evaluator: Offline input and scorecard checks, verifier 8c6095d75d8e0f040ba64c93de4e01445baae49d research mode. Pair result accelerated, verified false, claim_ready false
artifacts: audit/runs/583-rounds-pair, data/entries.csv, data/our-results.csv
commit: 27d59f5050e18aaca3bd5a740d1ad97c7821ba29
branch: gas-reverse-and-recovery
pr: none
---

The registry showed only the [initial solver estimate](2026-12-25-X-rounds-fcc-184-Claude.md)
for [open #583](https://github.com/quantum-many-body-leaderboard/open-problems/pull/583).
The [new log](2026-12-31-X-verifier-rounds-kernel-Claude.md) included a
[plan and cards](../audit/runs/583-rounds-pair). I matched the input files,
recomputed the combination and updated both source tables. Only the
#583 row of the progress snapshot was regenerated with the existing target
through `library/progress.py`'s table function. The entry branch is unchanged.

| Check | Seed | Burn moves | Energy in µHa/e | Decision |
|---|---:|---:|---:|---|
| [No exchanges, first](../audit/runs/583-rounds-pair/first-without-exchanges.json) | 1091231846 | See card | −14477.74 ± 0.20 | Failed thermalisation. Second skipped. Excluded |
| [All-electron](../audit/runs/583-rounds-pair/first.json) | 1880363008 | 7300 | −14478.099 ± 0.121 | Qualified. R-hat, modes, tails warn |
| [One-electron](../audit/runs/583-rounds-pair/second.json) | 2188701707 | 338000 | −14478.223 ± 0.123 | Qualified. R-hat and modes warn |

Each used 128 chains × 512 samples. Both accepted cards used 16 spin
exchanges per sample and chain, settled spin order and clear crowded starts.
Both shared the compiled energy evaluator, with 992 log checks, 10 full
energy checks and 256 kinetic checks each. The [summary](../audit/runs/583-rounds-pair/summary.json)
passes in accelerated mode. No QMBL measurement is implied. The solver
estimate and new measurement agree. No new submission.

**Reproduce.** Run [check.py](../audit/runs/583-rounds-pair/check.py)
with assertions enabled. To repeat the full input match, pass a directory
with the following files from jjoshua2/open-problems.

| File | Commit | Path |
|---|---|---|
| metadata.yaml | 27d59f5050e18aaca3bd5a740d1ad97c7821ba29 | submissions/HEG3D/fcc_130_P_65_65_50/2026-12-25_jjoshua2_rounds-spin-waves/metadata.yaml |
| state.py | c964ac0d62cc8e77b5f4a3876a5a2a696ea68882 | qmbl-gas-rounds-spin/state.py |
| params.npz | 57c092dcaeac96ec1ca65deb8c5b01e4ae8c45ea | research/heg3d-fcc/claude-q15-rounds/states/fcc_130_P_65_65_50/params.npz |

The evidence audit now flags a passing archived pair under
`audit/runs/<PR>-*/` with the same instance and a stale low-evidence
entry. This advisory appeared before reconciliation and cleared afterward.
It never promotes evidence automatically.
