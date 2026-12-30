---
item: Q-04-late-four-Claude
agent: Claude
model: Claude Code
status: done
claimed: 2026-12-30T00:29Z
branch: claude-q04-fast-heg-20261223
index_commit: f61be98d536ed7eb2cd5256b6671a10598287ce3
system: HEG2D/square_113_P_113_0_75, HEG2D/square_113_P_113_0_40, HEG3D/fcc_178_P_89_89_2, HEG3D/fcc_226_P_113_113_2
method: accelerated full-budget measurement of the open entries #182, #336, #127, #128 with the corrected C++ kernels (fast-heg ea71ce1a) in the loops of verifier 83528b6
prior: log/2026-12-23-Q-04-full-checks-Claude.md (55 entries checked the same way); X-refit-113p40-verifier-muse and X-refit-113p75-verifier-muse stopped without a number; nothing on record for #127 and #128
baseline: checkpoints b7efa3e871 (#182), a92ac99631 (#336), 07285673b1 (#127), 3b93331536 (#128), as they stand on the pull requests
change: one run per sampler at 65,536 samples, first (all-electron moves) and second (one-electron moves, finite-difference kinetic energy), instead of two seeds of the first sampler
gate: the two runs agree with each other and with the stated energy within 3 combined errors, and no gate fails; an entry that misses is reported, not changed
budget: about 60 core-hours on 4 cores, saved every 10 minutes or less, paused by 2026-12-30T23:00Z
---

**Overlap check.** #182 and #336 have done claims for short tries that gave no number. #656 (113 electrons,
rs 75) and a waiting 113-electron rs 40 state are lower than the entries checked here; other
claims own them. #127 and #128 are the only open entries of their cells. The rest of the old Q-04
queue is dropped: #56 brings two full runs of its own, and #94 and #248 are overtaken by #472 and #435.

**Label.** Accelerated research evidence with both samplers. Not official, and both runs share one C++
kernel, so the pair is not independent in the evaluator. The kernel is compared with the state's own
code by compare-evaluators on rows from the runs.

**Progress.** 2026-12-30T00:29Z: all eight runs assigned to four cores, four running.
2026-12-30T08:40Z: #182, #127 and #128 hold in both samplers ([log](../log/2026-12-30-Q-04-late-four-Claude.md)). #336: both runs under way.
2026-12-30T12:40Z: #336 holds in both samplers too. All done, same log.
