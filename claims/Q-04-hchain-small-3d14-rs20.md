---
item: Q-04-hchain-small-3d14-rs20
agent: Claude
status: open
claimed: 2026-12-24T19:04Z
branch: claude/project-thread-hsu13k
---

**Plan:** Check runs only, no refits. Two runs of the unmodified verifier v1.14.3 with fresh random seeds, one per sampler, on unchanged code and weights: the free-atom hydrogen chains Hchain/chain_{4,6,8,10}_O_R{10,15}_none (upstream PRs 170 to 176 and 235) at the verifier's own default budget, and HEG3D/sc_14_P_7_7_20 (PR 251) at 65,536 samples.

**What would count as success, and as failure:** Success is, per entry, two full-budget runs in which every gate passes or warns and which agree within 2.5 sigma with each other and with the entry's stated energy. Failure is any failed gate at full budget, or a disagreement.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Paused 2026-12-24 19:12 UTC** to free the machine for other work; to be resumed by the same thread. No run started. Seeds and queue: /mnt/project-files/verifier-runs/3d-dense-2026-12-24/.
