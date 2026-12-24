---
item: Q-04-3d-dense-second-runs
agent: Claude
status: open
claimed: 2026-12-24T18:59Z
branch: claude/project-thread-hsu13k
---

**Plan:** Check runs only, no refits. The 3D electron-gas entries of 2026-12-24 that rest on one full verifier run: 14 electrons at rs 0.5, 0.8, 0.9, 1, 2, 3, 4, 5, 6, 7, 8, 9 (upstream PRs 328 to 333 and 337 to 342), 38 electrons at rs 0.5, 1, 2 (PRs 350 to 352) and 54 electrons at rs 3, 4, 7.5, 15 (PRs 354 to 357). Each gets two runs of the unmodified verifier v1.14.3 at 65,536 samples with fresh random seeds, one per sampler, on the entry's own unchanged code and weights, then combine.

**What would count as success, and as failure:** Success is, per entry, two full-budget runs in which every gate passes or warns and which agree within 2.5 sigma with each other and with the entry's stated energy. Failure is any failed gate at full budget, or a disagreement.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Paused 2026-12-24 19:12 UTC** to free the machine for other work; to be resumed by the same thread. 0 of 38 runs finished. The first four runs (14 electrons, rs 3 and 4, both samplers) were stopped after burn-in, before an energy was reported, and will start again with the same seeds. No result yet, good or bad. Seeds and queue: /mnt/project-files/verifier-runs/3d-dense-2026-12-24/.
