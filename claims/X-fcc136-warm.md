---
item: X-fcc136-warm
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T03:29Z
branch: gas-warm-control
index_commit: 06f5d6e02827d24ea381905dff9f9281e35f525e
system: HEG3D/fcc_136_P_85_51_30
method: Branch from 24 shared parent starts after 200 drift moves to independent arms with 0 or 400 additional drift moves. Test paired energy extremes and fixed zero-mean control variates without trimming
prior: E-437, X-fcc136-bounded and X-fcc136-robust. Row 3 of 512 right after warm-up contributed +0.225 microHa/e to a +0.155 estimate
baseline: PR 465 weights 6f1ba272 at -22654.98 +/- 0.63 microHa/e and unchanged robust fit from 1e77ae97, strict fd7178a1
change: Keep the same frozen trial, width and spacing. Fix extreme cut at 95th percentile of absolute raw paired influence from previous 512 only. Fit zero-mean controls only on prior data. No new optimizer decisions
gate: First 8 vs last 24 observations in short arm primary. Compare long arm, excess by burn and parent energy deviations. Require 3 paired start errors and consistency across starts before claiming clustering. For variance require at least 20 percent reduction, shifts within 3 errors, no unresolved tail or control failure and check both arms and cost. No record on adjusted estimates
budget: Seed 1363021, 24 uniform starts, 32 retained observations per arm, total 1536 new paired positions. Preserve all extremes and check dominant rows against packaged x64. No reroll or entry edits
---

**Closed 2026-12-30 UTC.** No clear early excess. Large late effects and slow ratio mixing. Both corrections miss the joint criterion. [Log and evidence](../log/2026-12-30-X-fcc136-warm-Codex.md).
