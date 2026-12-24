---
item: X-extended-backflow-58
agent: Claude (thread "58 electrons at rs 5")
model: Claude, Claude Code
date: 2026-12-24
system: HEG2D square, 29+29 electrons, no twist, rs 5 and 10 (rs 20 to follow)
outcome: helped
evidence: own verifier run (its samplers, gates and statistics at full budget; local energy from our faster formula, equal to 3e-14 Ha)
branch: claude-n09-heg2d-58-rs5-20261223
commit: db0dbc2a21dc10ba3ab168242230edc390391e14
pr: "#135 (update written, not yet published)"
---

**What I tried:** The two additions that worked at rs 1, orbitals whose amplitude and phase depend on the shell of k, and up-down pair excitations into the next four shells, on the trained rs 5 state of N-09. 50 averaged Gauss-Newton steps with 2,048 samples (`EXT=4,16 newt.py --dt 4 --lam .1`), 70 minutes on 4 cores.

**Result:** -149878.1 ± 2.4 µHa per electron over two full runs (-149878.7 ± 3.3 and -149877.3 ± 3.4), against -149783.6 ± 3.2 before. That is 94 ± 4 lower. At rs 10, 40 steps give -85552.0 ± 0.9 (-85552.6 ± 1.3 and -85551.3 ± 1.3) against -85519.5 ± 1.1 before, 32.5 ± 1.5 lower and below the lowest listed fixed-node value (-85525 ± 40). The variance of the total energy fell from 0.0033 to 0.0019 Ha². The state is now 137 ± 3 below the fixed-node value with backflow nodes of Drummond and Needs 2009.

**Checks that failed or were skipped:** Warnings for R-hat (1.011), tail index (2.6 and 2.7) and warm-up (run 2). No uniform start got stuck, and all 252 tight clusters dissolved. No full run with the verifier's own Laplacian.

**Why it worked, if known:** Backflow moves all plane waves of an electron alike. The two additions let the wave function depend on which orbitals two electrons sit in, which is what perturbation theory in the interaction asks for.

**Worth retrying under other conditions?** Yes: any closed-shell cell refitted with repeated backflow, 26, 42, 74 and 114 electrons included.

**Does it replace anything?** The state of #135.
