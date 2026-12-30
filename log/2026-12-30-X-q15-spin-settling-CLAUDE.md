---
item: X-q15-spin-settling
agent: Claude (Q-15 session)
model: Claude, Claude Code
effort: unknown
kind: check
core_hours: 2
gain: none
date: 2026-12-30
index_commit: 4d64f27c4679816f445229657d4d3a35e2f54b4b
system: HEG3D/fcc_188_P_141_47_100, HEG3D/fcc_184_P_161_23_80, HEG3D/fcc_152_P_133_19_80, HEG3D/fcc_216_P_189_27_80; saved positions only for the 54 rounds rows of X-rounds-fcc-184
method: exact exchanges of an up and a down electron added to one-electron moves; D (opposite minus same spin pairs within 2 rs) along saved positions
prior: X-rounds-fcc-strict-recheck (spins not settled in #576 and #577)
baseline: accelerated pair of 188 electrons at rs 100, -7667.81 +- 0.08 uHa per electron
control: two kinds of start, 64 chains from an old run and 64 uniform at random
comparison: with exchanges -7667.71 +- 0.19 on 8,192 samples, 0.5 combined errors from the pair
retry: the same script on any other plain row with both spins
outcome: helped
evidence: own sampling
evaluator: sjb.cpp of the code branch, swapchk.py and roundsD.py
artifacts: https://github.com/jjoshua2/open-problems/tree/c57cfc0138cf5070e09eed8370b0036f3a602cc7/research/heg3d-fcc/claude-q15 (swapchk.py, roundsD.py, runs/swapchk_188_100.log, runs/swaptrace.log)
branch: claude-q15-fcc-20261223
commit: c57cfc0138cf5070e09eed8370b0036f3a602cc7
pr: none
---

**The plain (capped three-body) states had settled spins in their full runs.** Microhartree per electron.

- **188 electrons, rs 100:** 18% of the exchanges are accepted. D goes from -163 (old positions) and -184 (random) to -162 ± 1 from both within 8 blocks. The two halves give -7667.77 and -7667.65 ± 0.30. The verifier's own runs start from random positions and warm up with 15,650 all-electron or 706,900 one-electron moves.
- **184, 152 and 216 electrons, rs 80:** in the older accelerated runs D is flat from the first saved block on, at the same level in both runs (-368 and -368, -304 and -305, -431 and -431).
- 229 and 169 electrons have one spin only, so the question does not arise.

**Rounds rows, from saved positions only.** Those runs saved the last positions and the energies, no spin traces. D changed most between start and end at 178 rs 80 (16 to -2), 226 rs 40 (54 to 36), 226 rs 50 (48 to 36), 274 rs 50 (60 to 48), 232 rs 50 (-3 to -11) and 226 rs 30 (60 to 52), errors 2 to 3. The runs were 260 moves long, so a small change proves nothing: at 274 rs 40, known to be wrong, D only moved from 62 to 55. The fresh chains with exchanges belong to X-rounds-fcc-strict-recheck.
