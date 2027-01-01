---
item: X-mpo-523-sampling-recovery
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2027-01-01T00:19Z
branch: research-mpo-block-sampling-523
index_commit: f930d25de8ccfed120e6040bd003c51a2b0047b9
system: J1J2/rectangular-8x16_128_PO_0.5
method: Bounded block MPS amplitudes for the independent NetKet cross-check of frozen PR 523
prior: X-verifier-dec31-release-audit, X-light-audit-523-muse and X-cylinder-dmrg
baseline: Original eb8bc27 first score matches the file but skips sampling at 8.98 GB. Frozen a2972fb9018e94b556177c3ef117a966b5b9df83e62174009197407691531a31
change: Estimate right canonical and batched memory from symmetry blocks, restrict working rows and keep all nonzero connected states
gate: Compare full and tiled estimates and seeded checks on controls. Require 512 samples on both seeds, unchanged gauge and NetKet gates, same energy to stored precision and no cap increase.
budget: Local component tests plus a single hosted attempt capped at 180 minutes with seeds 20270523 and 20280523. Stop on failure or input mismatch.
---

The completed metadata and solver claims cover other work. Only this diagnostic recovery reuses the frozen state from batch 0, after the memory estimator skipped the first sampling check. Preserve the [original run](https://github.com/jjoshua2/verifier/actions/runs/53055132951/job/164286548746). No refitting, competing measurements, pin changes or submissions.

**2027-01-01 UTC.** [Candidate a4af5b9](https://github.com/jjoshua2/verifier/pull/65) passed 110 local checks, one opt-in Hubbard test skipped. Real and complex comparison controls preserved the measured statistics with 512 draws. The standalone [attempt 53061658974](https://github.com/jjoshua2/verifier/actions/runs/53061658974) uses [a1b6772e](https://github.com/jjoshua2/verifier/commit/a1b6772e3de020f549a8d56dc3c957336804bb4c), the same runtime plus workflow and inputs. Do not launch another. Archive the return separately beside the [original incomplete check](../audit/verifier-dec31-release/jobs/53055132951/164286548746/523/summary.json).

**December 31, 7:46 p.m. Eastern.** The [mixed-storage correction](https://github.com/jjoshua2/verifier/commit/552ed0c4a6715a32a28464b5ebf930a32c71d580) changes the estimate when a complex QR carry promotes earlier real tensors. [Checks and local integration results](../log/2026-12-31-X-verifier-dec31-release-audit-Codex.md) cover this candidate. #523 is entirely float64. Its original recovery job [164307875252](https://github.com/jjoshua2/verifier/actions/runs/53061658974/job/164307875252) stays frozen. No second recovery is authorized by this claim.

**Completed December 31, 8:01 p.m. Eastern.** Both seeded checks passed with 512 draws, all gates, and the original limit. Optional variance was skipped. The [final log](../log/2026-12-31-X-mpo-523-sampling-recovery-Codex.md) links the original attempt, public cards and reproducibility details. No further run is needed.
