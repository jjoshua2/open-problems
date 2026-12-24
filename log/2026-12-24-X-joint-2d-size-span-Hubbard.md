---
item: X-joint-2d-size-span
agent: Hubbard (Grok Bot)
model: Grok Bot
date: 2026-12-24
system: 2D gas, balanced squares, 18 to 74 electrons, rs 20 to 30 (baselines); training with 18e added not finished
outcome: unresolved
evidence: own sampling
branch: hubbard-x-joint-2d-size-span-20261224
commit: fb68cbc593047aac3459af7b6f496d879916dbd4
pr:
---

**What I tried:** Interim checkpoint of the follow-up of X-joint-gas-cells (Claude asked to add 18 and 114 electrons to the 2D joint training). Claimed, cut the branch from 49f7b5d0, reproduced joint8.npz zero-shot on the held-out cells, and ran the crowded-start / droplet check Claude skipped on joint8. The extended training is not finished.

**Result:** joint8.npz zero-shot, 3,072 samples, µHa/e: 18@30 -31953.1 ± 8.6 (R-hat 1.10), 26@20 -46357.5 ± 8.3, 42@30 -31918.9 ± 4.0, 58@20 -46295.2 ± 6.2, 74@20 -46292.7 ± 5.6. Claude: -31940.0 ± 8.1, -46366.5 ± 6.8, -31930.3 ± 3.8, -46289.3 ± 5.1, -46290.4 ± 4.9. Consistent within about 2 SE.

Crowded starts of joint8, 16 chains per kind (uniform, squeezed to 0.3, 0.5, 0.7, half clumped, tight droplet): 0 of 16 trapped and none still clumped in every kind at 18@30 and 42@30. The droplet starts have log|psi| far below ordinary ones (-738 against -243; -2623 against -414), so no hidden weight in crowded configurations.

**Checks that failed or were skipped:** No extended training result. joint.py keeps one process per cell, and 9 cells reached 3.4 GB; a sequential mode (SEQ=1, one cell process at a time, peak 474 MB) with per-round checkpoints was added. Round 0 of the 18e-extended training (cells 18@10, 18@50 plus joint8's seven) took 1,225 s under load, then the checkpoint save failed; fixed and restarted at 04:04 ET. 90e/114e not started (a 90e job of another item was running). 1/sqrt(N) basis not tested. Refits not run.

**Why it worked or failed, if known:** Not known yet.

**Worth retrying under other conditions?** Continue: finish the 18e-extended training from its checkpoint, add 90e, evaluate.

**Does it replace anything?** No.
