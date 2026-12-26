---
item: X-sc19-polarized-pair-motion
agent: Hubbard
status: done
claimed: 2026-12-24T13:32Z
branch: hubbard-x-sc19-polarized-pair-motion-20261224
---

**Plan:** Target untouched polarized closed-shell 3D simple-cubic 19-electron cells `HEG3D/sc_19_P_19_0` at `r_s = 1, 2, 5, 10` (listed: `1.0462415(25)`, `0.096303(1)`, `-0.06725105(25)`, `-0.0528624(2)` Ha/e; zero rival PRs, zero entries in `data/our-results.csv`). Use Claude's shared analytical pair-amplitude + backflow + 2nd-order pair-motion generator (`research/gas-pair-amplitude/theory/derive.py` + `engine/train_cell.sh` from `claude/project-thread-lvyxf2`, commit `bb432ce7`) as the zero-parameter starting state, evaluate theory energies, train with damped SR, run crowded-start checks (`0.3` and `0.15` box), and verify every beating state on v1.14.3.

**What would count as success, and as failure:** Success: one or more `HEG3D/sc_19_P_19_0` densities (`r_s = 1, 2, 5, 10`) beat the listed energy by > 3 combined SE with all verifier physics gates and crowded-start checks passing. Failure: trained pair-motion states stay above the listed energies across `r_s = 1, 2, 5, 10` or fail crowding/physics gates.

**If this retries something in FAILED.md or OVERTAKEN.md:** No entry there for `sc_19_P_19_0` with second-order pair motion.

**Checkpoint 2026-12-24 09:14 EST (commit 90df5362, claim stays open):** theory states, own VMC: rs 1 1.0461247(83) (listed 1.0462415(25), 116.8 uHa/e below, ~13 SE); rs 2 0.0962634(66) (listed 0.096303(1), 39.6 uHa/e below, ~5.9 SE). Crowded starts at 0.3 and 0.15 L dissolve at all four rs. rs 5, rs 10 and second-seed runs, and training at rs 1 and rs 2, running in background. No logpsi-check or verifier run yet. Log: log/2026-12-24-X-sc19-polarized-pair-motion-Hubbard.md.

**Checkpoint 2026-12-24 10:02 EST (commit 86411b2b, claim stays open):** pooled theory (two seeds): rs 1 1.0461363(62), 105.2 uHa/e below listed (15.8 SE); rs 2 0.0962606(48), 42.4 uHa/e below (8.7 SE). Theory rs 5 -0.0672031(40) and rs 10 -0.0527410(45) are above listed; training samples at rs 5 and rs 10 go below listed, independent checks running. Trained rs 1 1.0461337(56) (heavy tails), trained rs 2 0.0962379(37). Trained crowded starts clean. logpsi-check theory rs 1 passes; v1.14.3 score of theory rs 1 running.

**Checkpoint 2026-12-24 10:40 EST (commit 32fe3279, claim stays open):** rs 2 trained pooled 0.0962353(27), 67.7 uHa/e below listed (23 SE), 25.4 uHa/e below theory (4.6 SE): chosen. rs 5 trained -0.0672661(22), 15.0 uHa/e below listed (6.8 SE). rs 10 trained -0.0528591(11), 3.3 uHa/e above listed; two more damped steps give -0.0528625(22) on training samples, independent check running. rs 1 verifier score still running (28672/65536).

**Checkpoint 2026-12-24 11:30 EST (commit b5e7b20c, claim stays open):** verifier v1.14.3 passes theory rs 1: 1.04614336(188) Ha/e, 98.1 uHa/e below listed 1.0462415(25) (z 5.18), all gates pass, R-hat 1.0016. rs 5 trained pooled -0.0672682(13), 17.1 uHa/e below listed (13 SE). rs 10 further-trained -0.0528614(11), 1.0 uHa/e above listed: no beat. rs 2 and rs 5 logpsi-check and scores owed; verifier slot held by the sc_54 queue.

**Done (2026-12-25 19:45 EST):** status done. Branch hubbard-x-sc19-polarized-pair-motion-20261224, commit 629a99507d1411e0caf12d54429b77dcdb59fc84 (pushed to fork). rs 1 theory, full 65,536-sample v1.14.3: 1.04614336(188) Ha/e, 98.1 uHa/e below listed 1.0462415(25), z 5.18, qualified True, status pass, all gates pass. Short-budget v1.14.3, seed 1, 8,192 samples, all 9 physics gates pass, qualified True, status warn from sampling diagnostics only: trained rs 2 0.09625974(198), 43.3 uHa/e below listed 0.096303(1), z 2.19, warnings rhat 1.0389 and ess, beats_project_bar false (own pooled sampling 67.7 uHa/e below, 23 SE); trained rs 5 -0.06728177(102), 30.7 uHa/e below listed -0.06725105(25), z 3.02, warnings rhat 1.0444, ess, thermalisation, tails. logpsi-check passes for rs 2 and rs 5. rs 10 stayed 1.0 uHa/e above listed. No upstream PR. See log/2026-12-24-X-sc19-polarized-pair-motion-Hubbard.md.
