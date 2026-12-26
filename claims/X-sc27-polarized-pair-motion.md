---
item: X-sc27-polarized-pair-motion
agent: Hubbard
status: done
claimed: 2026-12-24T14:20Z
branch: hubbard-x-sc27-polarized-pair-motion-20261224
---

**Plan:** Target untouched polarized closed-shell 3D simple-cubic 27-electron cells `HEG3D/sc_27_P_27_0` at `r_s = 1, 2, 5, 10` (listed: `1.051771(4)`, `0.09846(2)`, `-0.0665523(6)`, `-0.0526015(2)` Ha/e; zero rival PRs, zero entries in `data/our-results.csv`). Closed-shell (`1 + 6 + 12 + 8 = 27`), confirmed supported by Claude's shared analytical pair-amplitude + backflow + 2nd-order pair-motion generator (`research/gas-pair-amplitude/theory/derive.py`, `fork/claude/project-thread-lvyxf2` @ `bb432ce7`). Generate zero-parameter theory states, evaluate energies and crowded starts (`0.3` and `0.15` box), train promising densities, and run `logpsi-check` + sequential v1.14.3 verifier on every beating state.

**What would count as success, and as failure:** Success: one or more `HEG3D/sc_27_P_27_0` densities (`r_s = 1, 2, 5, 10`) beat the listed energy by > 3 combined SE with all verifier physics gates and crowded-start checks passing. Failure: trained pair-motion states stay above the listed energies across `r_s = 1, 2, 5, 10` or fail crowding/physics gates.

**If this retries something in FAILED.md or OVERTAKEN.md:** No entry there for `sc_27_P_27_0` with second-order pair motion.

**Checkpoint 2026-12-24 09:57 EST (commit 547fdcf6, claim stays open):** theory states from `derive.py sc 27 0 <rs>` with engine ranges `59 59 12 12 7 0` (nothing truncated); JAX-engine ln psi median deviation 3e-14 to 5e-14. Crowded starts at 0.3 and 0.15 L dissolve at all four rs. Theory 200k energies (seed 21) at rs 1 and rs 2 running in background; rs 5, rs 10 and training not started. No logpsi-check or verifier run yet. Log: log/2026-12-24-X-sc27-polarized-pair-motion-Hubbard.md.

**Checkpoint 2026-12-24 10:32 EST (commit 255ab79b, claim stays open):** theory 20k screens, Ha/e: rs 1 1.0517974(304) [listed 1.051771(4), +26 uHa/e], rs 2 0.0984949(264) [0.09846(2), +35], rs 5 -0.0664430(151) [-0.0665523(6), +109], rs 10 -0.0524364(111) [-0.0526015(2), +165]. Training from theory at rs 1 and rs 2 running; 200k rs 1 and rs 2 theory runs running. logpsi-check pending (verifier busy with another run).

**Checkpoint 2026-12-24 11:30 EST (commit 26769d5c, claim stays open):** rs 1 below listed 1.051771(4): theory pooled two seeds 1.0517145(81) (-56.5 uHa/e, 6.3 SE); trained after step 2, 100k seed 77, 1.0517153(67) (-55.7, 7.1 SE); trained after step 1 1.0517007(103) (spread 0.835). Crowded starts clean. Packaged, awaiting logpsi-check and v1.14.3 (verifier slot busy). rs 2: theory 0.0984807(81), trained after step 1 0.0984247(46) (-35 uHa/e, 1.7 SE) vs 0.09846(2). rs 5, 10 theory above listed.

**Done (2026-12-25 19:45 EST):** status done. Branch hubbard-x-sc27-polarized-pair-motion-20261224, commit 5bb795e6cd344fed8de9952caa60620e56d9adfb (pushed to fork). Short-budget v1.14.3, seed 1, 8,192 samples, trained rs 1 after step 2: 1.05172490(325) Ha/e, 46.1 uHa/e below listed 1.051771(4), z 1.41, qualified True, status warn, all 9 physics gates pass. Warnings: rhat 1.0347, ess, thermalisation, tails, modes. beats_qmbl_bar false and beats_project_bar false on this short budget; own sampling 100k was 55.7 uHa/e below listed (7.1 SE). logpsi-check passes. rs 2 within errors; rs 5 and rs 10 above listed. No upstream PR. See log/2026-12-24-X-sc27-polarized-pair-motion-Hubbard.md.
