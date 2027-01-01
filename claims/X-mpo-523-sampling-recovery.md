---
item: X-mpo-523-sampling-recovery
agent: Codex
model: GPT-6, Codex Work
status: open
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
