---
item: X-verifier-270-rollout
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown (CPU regression tests)
gain: none
date: 2026-12-29
index_commit: 50b3924e366ea8c0dea347377b3c9779fb2d1013
system: Research verifier, index launcher and swarm adoption
method: Merge spin diagnostics and guided burn with Impurity MPS, audit new headers and historical misses
prior: verifier PRs 3, 4, 5 and open-problems PRs 51, 53, 54
baseline: bundled 9d3ac17, stable 382c83d, spin 03ba50d and Impurity 4ec3ca2
control: passed full Hubbard analytic comparison, final Impurity constant-draw pair, negative checks, index launch and evidence tests
comparison: Hubbard +0.00011953 ± 0.00012160 per site vs exact. Identical SOC 9 draws failed on 2.7.0 then passed unchanged on 2.7.1
retry: Integrate restart and acceleration individually only after parity, interruption and timing controls
outcome: helped
evidence: audit
evaluator: jjoshua2/verifier 8b25c4adb0d834855197236cb6197d6fb8a52202 and 26ecd95d430f5f2b24f21cb1c4c84410a74cd510
artifacts: audit/swarm/2026-12-29.json, audit/swarm/controls.json, audit/swarm/README.md and verifier regression tests
branch: integrate-spin-impurity and verifier-270-index
commit: verifier 26ecd95d430f5f2b24f21cb1c4c84410a74cd510, index files in this change
pr: https://github.com/jjoshua2/verifier/pull/6 and https://github.com/jjoshua2/verifier/pull/7
---

[Worker review](../audit/swarm/README.md) · [Control extracts](../audit/swarm/controls.json) · [Default launcher](../VERIFICATION.md#what-changed-in-27). No record, new candidate or upstream submission. Historical pins stay intact.

| Attempt | Inputs and plan | Outcome |
|---|---|---|
| Integration | Spin #3 and #4 plus stable #5, local 6aec13c, tree identical to stable 8b25c4a | 206 focused tests passed. Ran the opt-in Hubbard test separately. |
| Analytic Hubbard | Synthetic 3×3 periodic test, 1213 first and 2213 second, 64 and 128 chains, 256 burn sweeps, 131072 each | −0.8513532933(1216) per site vs −0.8514728205 exact. Passed with no warnings. |
| SOC 9 constant product | 8b25c4a, 36 particles, canonical order, first 18 sites doubly occupied, others empty. First seed 731, 512 Born draws | Failed sampling at −11.30 SE, second skipped. A reduction changed the repeated value by roundoff. |
| Same fixture after repair | Local d3760f8 then default index launcher at 26ecd95, same file, seeds 731 and 1463, 512 draws each. No burn or chains | Both checks passed, contracted total −63.62972443004869, both z=0. The exact Hamiltonian variance is 0.462714836 despite zero sampled spread. Never infer convergence from this sample statistic. |
| Patch tests and adoption | Impurity evidence and oracle, MPS, pair and research tests. Index test discovery. | 109 verifier tests passed with the opt-in test excluded. 84 index tests passed. No conflicts in 55 accelerated combinations. Counts overlap earlier suites. |

Use the full verifier checkout with its pinned dependencies and 64-bit JAX. Reproduce the analytic test using `QMBL_FULL_PAIR=1 python -m pytest -q tests/test_pair.py::test_hubbard_pair`. The constant-sample regression in [PR #7](https://github.com/jjoshua2/verifier/pull/7) includes a one-ULP variation and an incorrect contracted energy. Recreate the smoke fixture from that checkout, using an empty output directory and one BLAS thread.

```python
import numpy as np
from adapters.mps_numpy import write_mps
from qrec_verify import instance, mps

inst = instance.load("Impurity/TB-DMFT-SOC_9")
order = list(range(30))
ts = [np.eye(4)[3 if i < 18 else 0].reshape(1, 4, 1) for i in order]
energy = mps.contract(ts, mps.build_impurity_mpo(inst, order))["value"]
write_mps("fixture.h5", ts, order, "electron", energy=float(energy))
```

```sh
python "$INDEX/verify.py" pair --instance-file instances/Impurity/TB-DMFT-SOC_9.json \
  --mps fixture.h5 --dir smoke-imp-final --seeds 731 1463
cd "$INDEX"
python3 -B -m unittest discover -s library -p 'test_*.py'
python3 -B library/audit_evidence.py
python3 -B library/triage.py --audit
```

The [runtime snapshot](../verifier/MANIFEST.json) is exported from the merged commit. No upstream pin change. Audit flags and follow-up conditions live in [the dated report](../audit/swarm/README.md) and [searchable data](../data/experiments.jsonl).
