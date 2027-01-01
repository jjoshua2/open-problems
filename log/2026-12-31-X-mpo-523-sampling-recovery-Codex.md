---
item: X-mpo-523-sampling-recovery
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: 1.038 for the recovery command, local component time excluded
gain: none
date: 2026-12-31
index_commit: f930d25de8ccfed120e6040bd003c51a2b0047b9
system: J1J2/rectangular-8x16_128_PO_0.5
method: Bounded block MPS amplitudes for the independent NetKet cross-check of frozen PR 523
prior: X-verifier-dec31-release-audit, X-light-audit-523-muse and X-cylinder-dmrg
baseline: Original eb8bc27 first score matches the file but skips sampling at 8.98 GB. Frozen a2972fb9018e94b556177c3ef117a966b5b9df83e62174009197407691531a31
control: On real and complex 3×4 fixtures, tiled amplitudes match full calculations on the same draws. Both #523 sampling and QR checks passed with the original seeds.
comparison: Deterministic energy −0.49554444346804805 per site, +3.1952e−11 versus the rounded index value. No fitted improvement. Largest absolute sampling z was 0.794 or less.
retry: Complete. Preserve both attempts. No further replay for this claim.
outcome: helped
evidence: research only
evaluator: Research 2.11.0 on a1b6772e3de020f549a8d56dc3c957336804bb4c, runtime of a4af5b9debcecaa855524bfa93880a564509435c
artifacts: audit/verifier-dec31-release/jobs/53061658974/164307875252/523
branch: audit/dec31-mpo-523
commit: a1b6772e3de020f549a8d56dc3c957336804bb4c
pr: https://github.com/jjoshua2/verifier/pull/65
---

## Did the same state pass within the 8 GB sampling limit?

Yes. The [manifest](https://github.com/jjoshua2/verifier/blob/a1b6772e3de020f549a8d56dc3c957336804bb4c/mps-replay.json) fixes the 128-site cylinder, Sz = 0, J2 = 0.5, file, instance revision and digests. The [single recovery](https://github.com/jjoshua2/verifier/actions/runs/53061658974/job/164307875252) kept both seeds, all 512 draws per seed and both independent checks. No refit or change to the Hamiltonian. The total uses Pauli units, with divisor 512 for the per-site energy. No official label changed.

| Attempt and evidence | Seed | NetKet draws | Independent sample mean ± SE, total | z | Result |
|---|---:|---:|---:|---:|---|
| [Original first](../audit/verifier-dec31-release/jobs/53055132951/164286548746/523/first.json) | 20270523 | 0/512 | unavailable | — | Correct contraction, 8.98 GB estimate. [Pair stopped](../audit/verifier-dec31-release/jobs/53055132951/164286548746/523/summary.json) before the second run. |
| [Recovery first](../audit/verifier-dec31-release/jobs/53061658974/164307875252/523/first.json) | 20270523 | 512/512 | −253.7034201 ± 0.0193319 | +0.79325 | Gauge and sampling passed |
| [Recovery second](../audit/verifier-dec31-release/jobs/53061658974/164307875252/523/second.json) | 20280523 | 512/512 | −253.7184436 ± 0.0229131 | +0.01359 | Gauge and sampling passed |

The [entry](../audit/verifier-dec31-release/jobs/53061658974/164307875252/523/entry.json) gives the same contraction, −253.7187550556406 total, twice. Both sample means check that contraction. Their errors do not apply to the deterministic energy. The [original screen](../audit/verifier-dec31-release/jobs/53055132951/164286548746/523/plan.json) agreed within 8e−16 per site. Both QR log squared norms differed from the raw result by 6.66e−16, far below 1e−8. Both imaginary means were zero. The optional H² calculation still required an estimated 31.2 GB and was skipped. Physical variance remains unknown.

## Runtime and reproducibility

The [workflow](https://github.com/jjoshua2/verifier/blob/a1b6772e3de020f549a8d56dc3c957336804bb4c/.github/workflows/mpo-replay.yml) ran `/usr/bin/time -v python -u recheck_mpo.py 0` on a hosted Ubuntu 24.04 CPU runner with two numerical threads and float64 tensors, Python 3.13.18, NumPy 2.5.3, NetKet 3.23.0 and JAX 0.8.3. The [plan](../audit/verifier-dec31-release/jobs/53061658974/164307875252/523/plan.json) gives the source digest, dependencies and seeds. The 180-minute job timeout bounded the entire attempt. Wall time for the command was 1,995.83 s, user CPU 3,691.63 s, system CPU 44.32 s and maximum resident set 7,721,480 KiB (7.907 decimal GB). Exit status was zero.

The maximum bond dimension was 3,610 and maximum sector width 952. The sampler allowed 4,096 padded connections per batch. Leading arrays were estimated at 7.626 GB, with the cap unchanged at 8 GB. This estimate excludes process overhead. See the [summary](../audit/verifier-dec31-release/jobs/53061658974/164307875252/523/summary.json) and [checksums](../audit/verifier-dec31-release/cards.sha256). Replaying the original score decisions and combination reproduced the entry exactly. [Later mixed-type tests](2026-12-31-X-verifier-dec31-release-audit-Codex.md) concern a separate source revision. The #523 receipts remain bound to a1b6772e.
