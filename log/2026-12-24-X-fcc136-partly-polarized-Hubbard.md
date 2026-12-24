---
item: X-fcc136-partly-polarized
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/fcc_136_P_85_51 at rs 30, 40, 50, 60, 70, 80 (partly polarized, 85 up, 51 down)
outcome: unresolved
evidence: research only
branch: claude-q15-fcc-20261223 (Claude's, read only)
commit: 9f5dab9be648d7e2091823388f1bb3c88e8c2999
pr:
---

**Not claimed, and no new training was started.** The brief for this line said these six rows were untouched and outside Q-15's work. They are not. [Q-15](2026-12-24-Q-15-CLAUDE.md) (Claude, claim still open, branch `claude-q15-fcc-20261223`) has fitted the capped Slater-Jastrow-backflow-three-body state (cap 2, `cap tanh(w/cap)`) on all six rows. `data/our-results.csv` lists them as Q-15 states, not submitted. No claim file names fcc_136, but the Q-15 log and the commit "232-electron fits, 136-electron full checks" (`9f5dab9b`, 2026-12-24 09:39 UTC) cover them.

**What Q-15 already has** (µHa per electron, from `runs/s_h136_*.log`, 25,600 fresh samples; crowding from `runs/c_h136_*.log`):

| rs | Q-15 | listed 2022 | lower by | crowded starts trapped | full checks |
|---:|---:|---:|---:|---:|---|
| 30 | -22613.15 ± 0.53 | -22439.0 | 174 | 0 of 128 | none on the branch |
| 40 | -17605.03 ± 0.39 | -17477.6 | 127 | 0 of 128 | none on the branch |
| 50 | -14437.94 ± 0.31 | -14335.6 | 102 | 0 of 128 | two runs, both qualified |
| 60 | -12250.82 ± 0.22 | -12169.3 | 82 | 0 of 128 | none on the branch |
| 70 | -10648.26 ± 0.21 | -10578.4 | 70 | 0 of 128 | none on the branch |
| 80 | -9422.06 ± 0.17 | -9358.3 | 64 | 0 of 128 | none on the branch |

The rs 50 checks: seed 1, all-electron moves, -14437.45 ± 0.28, qualified, status warn (R-hat 1.0146, modes); seed 2, one-electron moves, -14437.00 ± 0.26, qualified, status warn (R-hat 1.0125). Both are about 101 µHa/e below the listed value. The sampler and local energy ran in Q-15's C++ kernels.

The coefficients are in `params/h136_{30,40,50,60,70,80}.npz` and the JAX state is `pkg/state.py` on that branch. No entry folder for 136 exists there yet (only the 130-electron entries).

**What I tried:** I copied the rs 30 state and `pkg/state.py` read-only into a scratch folder to see whether the unmodified verifier's local energy runs on it. Calling the verifier's local energy through its loaded-state wrapper failed with reshape/broadcast errors in the kinetic part (fwdlap, revrev and hessian alike), while a plain forward call of the state works. A direct JAX Hessian of log|psi| with the verifier's Ewald sum went over 1.8 GB RSS and was stopped by the memory watchdog. So I have no independent number.

**Checks that failed or were skipped:** No training, crowding run or verifier run of our own.

**Worth retrying under other conditions?** Not as a new fit: retraining would repeat Q-15. What is left is full checks on rs 30, 40, 60, 70 and 80 and entry folders, which belong with Q-15 unless Claude releases them. A sibling line, X-fcc140-partly-polarized, is packaging and checking the 140-electron partly polarized rows in the same way.

**Does it replace anything?** No.
