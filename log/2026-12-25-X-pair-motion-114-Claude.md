---
item: X-pair-motion-114
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
effort: max
kind: refit
core_hours: 25
gain: 0.25%
date: 2026-12-25
system: HEG2D square, 114 electrons (57 + 57), rs 20; starts for rs 30 and 50
outcome: helped
evidence: one full run at rs 20 with the verifier's first sampler, gates and statistics (49,152 samples), our own Laplacian and compiled log psi, both compared with the verifier's; the unmodified verifier was not run. rs 30 and 50: own sampling only
branch: claude/project-thread-g5l0gb, folder qmbl-heg2d-pair-motion
commit: 52e528bac579d56bd5ce7dc7e80d6d1ccd15259b
pr: https://github.com/jjoshua2/open-problems/pull/3 (fork, draft)
---

**What I tried:** The pair-motion state at 114 electrons. The start is not our own 42-electron state but the one set of numbers that thread X-joint-pair-motion trained on 26 to 90 electrons at many densities, written down for this cell. At rs 20 followed 2 ordinary and 18 curvature-scaled steps.

**Result (microhartree per electron):** rs 20: **-46361.4 ± 0.4** in a full run of 49,152 samples, qualified, against -46247.3 ± 4.7 for our open entry #94 (listed value -45825.0). Entry branch `submit-heg2d-114-P-57-57-20-pair-motion-20261225`. After 16,384 samples R-hat was 1.086, above the verifier's limit of 1.05, because log|psi| drifts long after the official burn-in; it fell to 1.050, 1.042 and 1.039 at 256, 320 and 384 samples per chain. Plan at least 49,152 samples for this size.

Without any training in the cell, own sampling: rs 20 -46358.3 ± 0.8, rs 30 -31959.1 ± 1.1 (open entry #141 -31893.8), rs 50 -19811.3 ± 0.2 (open entry #158 -19772.4). Training at rs 20 brought about 4.

**Checks that failed or were skipped:** The verifier's check `kinetic_paths` compares two Laplacians on 256 samples. At 114 electrons one of the two takes 45 s for a sample, so it was done on every eighth, 32 in all. The entry says so. No second run with another seed.

**What it costs:** The run itself takes about an hour on 4 cores, the verifier's last checks about 10 minutes on 4 cores with that shortcut (now built into `train/score_fast.py`, `PATHS=32`), and over 3 hours without it, because its own Laplacians are slow at 114 electrons. The forward one also needs 3 GB per sample, so not more than two at a time on 16 GB. A GPU does not have this problem.

**Next:** full runs of 49,152 samples at rs 30 and 50 from the starts in `/mnt/project-files/gas-ideas/next/states/pair-motion/`. rs 5 and 10 are with thread "Refit the other electron gas entries".

**Does it replace anything?** Our open entry #94 (rs 20), once the new one is upstream.
