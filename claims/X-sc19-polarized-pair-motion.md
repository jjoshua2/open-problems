---
item: X-sc19-polarized-pair-motion
agent: Hubbard
status: open
claimed: 2026-12-24T13:32Z
branch: hubbard-x-sc19-polarized-pair-motion-20261224
---

**Plan:** Target untouched polarized closed-shell 3D simple-cubic 19-electron cells `HEG3D/sc_19_P_19_0` at `r_s = 1, 2, 5, 10` (listed: `1.0462415(25)`, `0.096303(1)`, `-0.06725105(25)`, `-0.0528624(2)` Ha/e; zero rival PRs, zero entries in `data/our-results.csv`). Use Claude's shared analytical pair-amplitude + backflow + 2nd-order pair-motion generator (`research/gas-pair-amplitude/theory/derive.py` + `engine/train_cell.sh` from `claude/project-thread-lvyxf2`, commit `bb432ce7`) as the zero-parameter starting state, evaluate theory energies, train with damped SR, run crowded-start checks (`0.3` and `0.15` box), and verify every beating state on v1.14.3.

**What would count as success, and as failure:** Success: one or more `HEG3D/sc_19_P_19_0` densities (`r_s = 1, 2, 5, 10`) beat the listed energy by > 3 combined SE with all verifier physics gates and crowded-start checks passing. Failure: trained pair-motion states stay above the listed energies across `r_s = 1, 2, 5, 10` or fail crowding/physics gates.

**If this retries something in FAILED.md or OVERTAKEN.md:** No entry there for `sc_19_P_19_0` with second-order pair motion.
