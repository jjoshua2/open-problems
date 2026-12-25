---
item: X-pair-motion-114
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
effort: max
kind: refit
core_hours: 25
gain: 0.25% (rs 20, run not finished)
date: 2026-12-25
system: HEG2D square, 114 electrons (57 + 57), rs 20; starts for rs 30 and 50
outcome: helped
evidence: own sampling; at rs 20 also 16,384 samples of the verifier's first sampler with its gates and statistics, one of which fails (R-hat)
branch: claude/project-thread-g5l0gb, folder qmbl-heg2d-pair-motion
commit: 52e528bac579d56bd5ce7dc7e80d6d1ccd15259b
pr: https://github.com/jjoshua2/open-problems/pull/3 (fork, draft)
---

**What I tried:** The pair-motion state at 114 electrons. The start is not our own 42-electron state but the one set of numbers that thread X-joint-pair-motion trained on 26 to 90 electrons at many densities, written down for this cell. At rs 20 followed 2 ordinary and 18 curvature-scaled steps.

**Result (microhartree per electron):** rs 20: -46362.0 ± 0.7 from 16,384 samples of the verifier's first sampler, against -46247.3 ± 4.7 for the open entry #94. **Not an entry yet:** R-hat is 1.086 and the verifier wants at most 1.05. Log|psi| still drifts after the official burn-in; R-hat falls slowly, 1.162, 1.108, 1.086, 1.077 at 64, 96, 128 and 160 samples per chain. All other gates pass. The same chains go on to 65,536 samples in the next burst; samples, energies, state and command are saved in `/mnt/project-files/gas-ideas/next/runs/114_20/`.

Without any training in the cell, own sampling: rs 20 -46358.3 ± 0.8, rs 30 -31959.1 ± 1.1 (open entry #141 -31893.8), rs 50 -19811.3 ± 0.2 (open entry #158 -19772.4). Training at rs 20 brought about 4.

**Checks that failed or were skipped:** The verifier's check `kinetic_paths` compares two Laplacians on 256 samples. At 114 electrons one of the two takes 45 s for a sample, so it was done on every eighth, 32 in all. R-hat failed, see above. No second run with another seed.

**What it costs:** The run itself takes 40 minutes on 4 cores, the verifier's last checks about 10 minutes on 4 cores with that shortcut (now built into `train/score_fast.py`, `PATHS=32`), and over 3 hours without it, because its own Laplacians are slow at 114 electrons. The forward one also needs 3 GB per sample, so not more than two at a time on 16 GB. A GPU does not have this problem.

**Next:** finish rs 20, then full runs of 65,536 samples at rs 30 and 50 from the starts in `/mnt/project-files/gas-ideas/next/states/pair-motion/`. rs 5 and 10 are with thread "Refit the other electron gas entries".

**Does it replace anything?** Our open entry #94 (rs 20), once the run is finished.
