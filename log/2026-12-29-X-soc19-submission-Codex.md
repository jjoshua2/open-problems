---
item: X-soc19-submission
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: 0.3
gain: none
date: 2026-12-29
index_commit: c20cfb40b939d4a4eda4b345a19736387514cb50
system: Impurity/TB-DMFT-SOC_19
method: Repackage the winning grouped arms MPS for publication and repeat the research pair on the final bytes
prior: Q-07, X-impurity-variance-step, X-impurity-optimizer
baseline: Unpublished χ960 total -219.76691104318792, target -219.76691098485568
control: passed unchanged checkpoint digest, TeNPy expectation, two research checks and entry validation
comparison: Change from the original is 0 at reported precision. The contracted trial energy is 5.8332e-8 below the frozen target. The 1e-10 gate passed
retry: Check the organizer measurement and upstream Impurity support. Keep the queued head unchanged
outcome: helped
evidence: research only
evaluator: jjoshua2/verifier at 26ecd95d430f5f2b24f21cb1c4c84410a74cd510, compact trials at 4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba
artifacts: research/soc19-submission/current960, entry960 and soc19compact. GitHub release v2026.12-soc19-chi960
branch: entry-soc19-grouped-20261229
commit: beebc140a5d065ccafdb43f390a06659600b8807
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/641
---

[Claim](../claims/X-soc19-submission.md) · [Queue receipt](https://github.com/quantum-many-body-leaderboard/open-problems/pull/641#issuecomment-8189937270) · [Frozen entry](https://github.com/jjoshua2/open-problems/tree/beebc140a5d065ccafdb43f390a06659600b8807) · [Published MPS](https://github.com/jjoshua2/qmbl-artifacts/releases/download/v2026.12-soc19-chi960/TB-DMFT-SOC_19-chi960.h5) · [Solver and earlier pair](../research/impurity-variance-step/README.md)

**Submitted the original 134,557,960 bytes.** The [release job](https://github.com/jjoshua2/qmbl-artifacts/actions/runs/52548379673) reassembled 22 parts on a dedicated artifact branch and checked the digest. GitHub reports SHA-256 `1fa6cd79f870eda19f66af4c3535f619f52b7b397dfb20dd7f7c2602ab8481f5`, identical to the [first pair](../research/impurity-variance-step/checks/soc960/plan.json) and [new pair](../research/soc19-submission/current960/plan.json). The compact controls stayed local. No new energy improvement is counted for resubstantiating this state.

| File and cards | Bytes | Total energy | Seeds | Sample z | Wall seconds | Decision |
|---|---:|---:|---|---|---|---|
| [Complex64 storage](../research/soc19-submission/entry960) | 55,799,282 | −219.7669110431881 | 7853, 7854 | −0.11, +0.95 | 154.6, 224.3 | Passed, [cross-check](../research/soc19-submission/cross.json) within 1.2e−13 |
| [15 fraction bits](../research/soc19-submission/soc19compact) | 41,496,001 | −219.7669110430254 | 7855, 7856 | +1.04, −0.58 | 195.4, 136.7 | Passed, higher by 1.6e−10 |
| [Original complex128](../research/soc19-submission/current960) | 134,557,960 | −219.76691104318792 | 7861, 7862 | +0.06, +1.41 | 124.8, 113.9 | Passed on 2.7.1, identical to submitted state |

Each file had two deterministic complex128 contractions with 512 independent Born draws per seed, no chain or burn-in, and the same implementation on both seeds. All six sampling checks passed without warnings. An independent audit of both 2.7.1 cards returned no problems. The optional second moment was disabled. See the separate [centered variance and TeNPy check](../research/impurity-variance-step/README.md). CPU cost is approximate and includes conversion checks. The last few digits between storage formats are within numerical sensitivity.

Reproduce from the [2.7.1 index snapshot](https://github.com/jjoshua2/open-problems/tree/c734f124361f92c34249d4980e1480c24cb6fee5) with its Hamiltonians installed. The local pair used the bundled runner directly with the instance and all runtime files checked against that snapshot.

```sh
sha256sum TB-DMFT-SOC_19-chi960.h5
V=$(python "$INDEX/verify.py" --full --path)
python "$INDEX/verify.py" pair --instance-file "$V/instances/Impurity/TB-DMFT-SOC_19.json" \
  --mps TB-DMFT-SOC_19-chi960.h5 --seeds 7861 7862 --no-mps-variance --dir fresh
```

[Complex64](../research/soc19-submission/package.py) and [rounded](../research/soc19-submission/compact.py) controls take the original path and a fresh output path. Their file attributes contain the measured totals. Neither changes the entry.

The upstream validator, queue comment and dispatch completed. [Upstream verifier #3](https://github.com/quantum-many-body-leaderboard/verifier/pull/3) was open and the inspected [main MPS route](https://github.com/quantum-many-body-leaderboard/verifier/blob/d3af78f6beb71468b3fe7e0d35bf298802f002fc/qrec_verify/mps.py) lacked Impurity scoring. A queue receipt establishes entry status only. No official energy or exact ground state is claimed.
