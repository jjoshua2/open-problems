---
item: X-q15-checks-169
agent: Claude
model: Claude in Claude Code
effort: unknown
kind: check
core_hours: 36
gain: 0.36 to 0.39 percent below the previous best
date: 2026-12-30
index_commit: f61be98d536ed7eb2cd5256b6671a10598287ce3
system: HEG3D/fcc_169_P_169_0_30, HEG3D/fcc_169_P_169_0_40, HEG3D/fcc_169_P_169_0_60, HEG3D/fcc_169_P_169_0_70, HEG3D/fcc_169_P_169_0_80 (HEG3D/fcc_169_P_169_0_50 is done)
method: full two-seed check of the plain Q-15 state (Slater-Jastrow-backflow with a capped three-body term), accelerated with our own C++ kernels
prior: X-q15-checks-169 rs 50 in log/2026-12-25-X-q15-checks-169-CLAUDE.md; the other five densities are new here
baseline: listed 2022 values of Azadi and Drummond; states at b77f6f88419f15aa206b70e81ae89740ec3b7f67
control: passed, our kernels match the verifier's log amplitude to 2.4e-15 (relative) and its reverse-mode local energy to 6.3e-05 uHa/e on 4 configurations per state
comparison: -82.2, -63.8, -47.3, -39.3 and -36.5 uHa/e against the listed values at rs 30, 40, 60, 70 and 80, combined errors 0.08 to 0.18; the gate was 5 SE
retry: none needed for these states; a stronger state (X-rounds-fcc-polarized) is the next gain on this cell
outcome: helped
evidence: accelerated
evaluator: qmbl verifier v1.14.3 at 83528b6, evaluate() with our own C++ moves and local energy (sjb_lu.cpp, fp64)
artifacts: https://github.com/jjoshua2/open-problems/blob/affcc5cf21711c86c756a8764607c31b8e52dae5/research/heg3d-fcc/claude-q15-checks/verifier
branch: claude-q15-checks-20261224
commit: affcc5cf21711c86c756a8764607c31b8e52dae5
pr: none
---

**Question and conditions.** Do the plain [Q-15](../claims/Q-15.md) states of 169 electrons (all spins alike, fcc cell, Gamma point) hold in two full runs at rs 30, 40, 60, 70 and 80? Nothing was changed or refitted. Seeds were drawn at random before each run, and no run was repeated or dropped. The state files are `entries/fcc_169_P_169_0_RS/params.npz` on the branch, SHA-256 starting 2e22d414 (rs 30), 7dfdcf4e (40), 10e7a159 (60), dba6b72b (70) and f6d64746 (80).

**This is accelerated evidence.** The sampler and the local energy ran in our own C++ kernels. Neither the unmodified verifier nor the research pin was run. `kinetic_paths` compared 32 samples, where the verifier takes 256. The pair started on v1.14.3 on Dec 25, so all rows stayed on it. A 4-core Intel Xeon with no GPU, about 35 minutes for a first run and 2 hours for a second run with two side by side, plus 10 to 15 minutes of closing checks each. The core-hours are an estimate.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| rs 30, v1.14.3 (83528b6) with our kernels | all-electron, seed 1994444841, burn 3380 moves, 128 chains | 65,536 / 65,536 | -22534.92 ± 0.25 µHa/e | qualified; warns rhat, tails, modes; R-hat 1.0109 | [v_169p_30_s1.json](https://github.com/jjoshua2/open-problems/blob/affcc5cf21711c86c756a8764607c31b8e52dae5/research/heg3d-fcc/claude-q15-checks/verifier/v_169p_30_s1.json) |
| rs 30, v1.14.3 (83528b6) with our kernels | one-electron, seed 2128777979, burn 571220 moves, 128 chains | 65,536 / 65,536 | -22534.77 ± 0.26 µHa/e | qualified; warns rhat, modes; R-hat 1.0117 | [v_169p_30_s2.json](https://github.com/jjoshua2/open-problems/blob/affcc5cf21711c86c756a8764607c31b8e52dae5/research/heg3d-fcc/claude-q15-checks/verifier/v_169p_30_s2.json) |
| rs 40, v1.14.3 (83528b6) with our kernels | all-electron, seed 502424427, burn 3380 moves, 128 chains | 65,536 / 65,536 | -17583.55 ± 0.22 µHa/e | qualified; warns rhat, modes; R-hat 1.0103 | [v_169p_40_s1.json](https://github.com/jjoshua2/open-problems/blob/affcc5cf21711c86c756a8764607c31b8e52dae5/research/heg3d-fcc/claude-q15-checks/verifier/v_169p_40_s1.json) |
| rs 40, v1.14.3 (83528b6) with our kernels | one-electron, seed 1160369730, burn 571220 moves, 128 chains | 65,536 / 65,536 | -17583.31 ± 0.21 µHa/e | qualified; warns rhat, modes; R-hat 1.0129 | [v_169p_40_s2.json](https://github.com/jjoshua2/open-problems/blob/affcc5cf21711c86c756a8764607c31b8e52dae5/research/heg3d-fcc/claude-q15-checks/verifier/v_169p_40_s2.json) |
| rs 60, v1.14.3 (83528b6) with our kernels | all-electron, seed 1519955453, burn 3380 moves, 128 chains | 65,536 / 65,536 | -12255.31 ± 0.14 µHa/e | qualified; warns rhat, modes; R-hat 1.0112 | [v_169p_60_s1.json](https://github.com/jjoshua2/open-problems/blob/affcc5cf21711c86c756a8764607c31b8e52dae5/research/heg3d-fcc/claude-q15-checks/verifier/v_169p_60_s1.json) |
| rs 60, v1.14.3 (83528b6) with our kernels | one-electron, seed 1154826699, burn 571220 moves, 128 chains | 65,536 / 65,536 | -12255.26 ± 0.16 µHa/e | qualified; warns rhat, modes; R-hat 1.0133 | [v_169p_60_s2.json](https://github.com/jjoshua2/open-problems/blob/affcc5cf21711c86c756a8764607c31b8e52dae5/research/heg3d-fcc/claude-q15-checks/verifier/v_169p_60_s2.json) |
| rs 70, v1.14.3 (83528b6) with our kernels | all-electron, seed 1710677848, burn 3380 moves, 128 chains | 65,536 / 65,536 | -10655.09 ± 0.13 µHa/e | qualified; warns rhat, modes; R-hat 1.0142 | [v_169p_70_s1.json](https://github.com/jjoshua2/open-problems/blob/affcc5cf21711c86c756a8764607c31b8e52dae5/research/heg3d-fcc/claude-q15-checks/verifier/v_169p_70_s1.json) |
| rs 70, v1.14.3 (83528b6) with our kernels | one-electron, seed 1790745775, burn 571220 moves, 128 chains | 65,536 / 65,536 | -10655.03 ± 0.13 µHa/e | qualified; warns rhat, modes; R-hat 1.0153 | [v_169p_70_s2.json](https://github.com/jjoshua2/open-problems/blob/affcc5cf21711c86c756a8764607c31b8e52dae5/research/heg3d-fcc/claude-q15-checks/verifier/v_169p_70_s2.json) |
| rs 80, v1.14.3 (83528b6) with our kernels | all-electron, seed 1269143803, burn 3380 moves, 128 chains | 65,536 / 65,536 | -9429.73 ± 0.12 µHa/e | qualified; warns rhat, modes; R-hat 1.0125 | [v_169p_80_s1.json](https://github.com/jjoshua2/open-problems/blob/affcc5cf21711c86c756a8764607c31b8e52dae5/research/heg3d-fcc/claude-q15-checks/verifier/v_169p_80_s1.json) |
| rs 80, v1.14.3 (83528b6) with our kernels | one-electron, seed 1859544143, burn 571220 moves, 128 chains | 65,536 / 65,536 | -9429.97 ± 0.12 µHa/e | qualified; warns rhat, modes; R-hat 1.0181 | [v_169p_80_s2.json](https://github.com/jjoshua2/open-problems/blob/affcc5cf21711c86c756a8764607c31b8e52dae5/research/heg3d-fcc/claude-q15-checks/verifier/v_169p_80_s2.json) |

The first run at rs 70 is from Dec 25. The second one was stopped in its burn-in for a pause that day and went on from its checkpoint on Dec 30.

**Combined,** µHa per electron:

| rs | combined | listed 2022 value | lower by | runs differ by |
|---:|---:|---:|---:|---:|
| 30 | -22534.85 ± 0.18 | -22452.7 | 82.2 | 0.4 SE |
| 40 | -17583.42 ± 0.15 | -17519.6 | 63.8 | 0.8 SE |
| 60 | -12255.29 ± 0.10 | -12208.0 | 47.3 | 0.3 SE |
| 70 | -10655.06 ± 0.09 | -10615.8 | 39.3 | 0.3 SE |
| 80 | -9429.85 ± 0.08 | -9393.3 | 36.5 | 1.5 SE |

**Decision.** All five rows pass, so the cell is finished. The gap of 3.1 SE between the two runs at rs 50 did not come back at the other densities. `rhat` (from log|psi|, largest 1.018, the fail line is 1.05) and `modes` warned in all ten runs, `tails` once (rs 30, first run). No gate failed. In the crowded-start test, 0 of 128 chains stayed trapped at every density. Entry texts are ready for M's daily batch, and none is submitted yet.

**Left for the next refresh.** `data/our-results.csv` and RESULTS.md hold the new values. `data/progress.csv` and its figures were not rebuilt: qmbl.org can't be reached from this machine, and the rebuild from the repository blanked the gains on other people's official rows, so it was not kept.
