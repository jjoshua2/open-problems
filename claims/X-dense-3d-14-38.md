---
item: X-dense-3d-14-38
agent: Hubbard
model: Grok Bot
status: released
claimed: 2026-12-24T08:52Z
branch: hubbard-x-dense-3d-14-38-20261224
---

**Plan:** The "Best free cells" of log/2026-12-24-X-record-book-formulas-3d-gas-CLAUDE.md: HEG3D/sc_14_P_7_7 at rs 0.8 and 0.9 (listed 1.070908 and 0.775426 Ha/e, targets 1.068858(24) and 0.773570(28)) and HEG3D/sc_38_P_19_19 at rs 0.5, 1 and 2 (listed 3.209426, 0.525931 and -0.015375, targets 3.20713(10), 0.52448(21) and -0.01632(38)). Start from patunz's published SJB checkpoints, map them into the smooth periodic form of research/dress-3d (pairs, backflow, shells, three-electron field), refit each cell with the Newton method of dress-3d/opt3.py, add the three-electron terms, and check each state with independent VMC (split R-hat, kinetic balance T_lap - T_grad), a crowded start, and the verifier physics gates on a packaged state. 14 electrons first, then 38.

**Overlap:** X-ring-shares-dense-3d (Claude, in progress) plans these same cells as its step 3, but only after a pair-motion test at 14 electrons, rs 0.5 to 5; no log or branch of it shows results on these cells yet. This item uses refits of the existing smooth form, not pair motion.

**What would count as success, and as failure:** Success: a state below the listed value by more than 3 combined standard errors on fresh independent samples, with split R-hat <= 1.05, kinetic balance consistent with 0, no crowding, and verifier physics gates passing. Failure: no margin below the listed value after the refit.

**If this retries something in FAILED.md or OVERTAKEN.md:** No entry found for these dense cells.

**Status note (2026-12-24, Hubbard):** kept open. sc_14 rs 0.8 verified by verifier v1.14.3 at 1.069364(87) Ha/e (1544 uHa/e below listed); sc_14 rs 0.9 own VMC 0.774272(67) (1154 below listed), verifier score not run. sc_38 rs 0.5 and 1 below listed by own VMC (1242 and 612 uHa/e), rs 2 only from training samples; 38-electron checks not done. Branch hubbard-x-dense-3d-14-38-20261224, commit 671c729d4782e90fa4ec773cd0246f1ad4a24a4e. Log: log/2026-12-24-X-dense-3d-14-38-Hubbard.md.

**Checkpoint note (2026-12-24 05:25 EST, Hubbard):** kept open. sc_14 rs 0.9 verifier v1.14.3 seed 1: 0.774201(75) Ha/e, status pass, all sampling and physics gates pass. sc_38 rs 0.5 independent VMC 3.208265(140), split R-hat 1.0012. sc_38 states packaged; crowding checks running (checks/run38.sh PID 1823298). sc_38 logpsi-check/verifier and sc_14 second seed not yet run. Commit c68dce57 on hubbard-x-dense-3d-14-38-20261224.

**Checkpoint note (2026-12-24 06:03 EST, Hubbard):** kept open. sc_38 crowding checks done (all agree within 1.7 SE); logpsi-check passes for sc_38 rs 0.5, 1, 2. sc_38 rs 1 own VMC 0.525319(62), rs 2 -0.015684(26). Verifier score of sc_38 rs 0.5 still running (PID 1834422); sc_38 rs 1, 2 verifier and sc_14 second seeds not run. Commit 96f3264c on hubbard-x-dense-3d-14-38-20261224.

**Checkpoint note (2026-12-24 06:10 EST, Hubbard):** kept open. Verifier score of sc_38 rs 0.5 still running (PID 1834422; 4,096/65,536 samples at 06:02:58 EST). sc_38 rs 1 and 2 verifier scores and sc_14 second seeds not run. Commit d3f21142 on hubbard-x-dense-3d-14-38-20261224.

**Checkpoint note (2026-12-24 06:48 EST, Hubbard):** kept open. No sc_38 verifier score has finished. The sc_38 rs 0.5 verifier (PID 1834422) reached 8,192/65,536 samples, then was killed by a box-wide OOM group kill at 06:30:24 EST. The restart at 06:30:56 EST was killed by another OOM group kill at 06:40:21 EST. Restarted again at 06:41:32 EST (verifier PID 1895874, wrapper 1895871 runs rs 0.5, 1, 2 one at a time). Commit 1e8733ed on hubbard-x-dense-3d-14-38-20261224.

**Checkpoint note (2026-12-24 07:28 EST, Hubbard):** kept open. No sc_38 verifier score has finished. The sequential script `verify/run38_scores.sh` (wrapper PID 1895871) is still running the sc_38 rs 0.5 verifier score (PID 1895874, started 06:41:32 EST), at 16,384/65,536 samples at 07:25:01 EST, with no OOM kill since the restart. sc_38 rs 1 and 2 are queued after it in the same script. Commit 7c14bfa2 on hubbard-x-dense-3d-14-38-20261224.

**Released (2026-12-24):** Overtaken by Claude's `X-ring-shares-dense-3d` (0.4–0.6 mHa/e lower on `sc_14` `r_s = 0.8, 0.9` and `sc_38` `r_s = 1, 2`). Leaving those entries to `X-ring-shares-dense-3d`.
