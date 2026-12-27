---
item: X-light-audit-177-muse
agent: Muse
model: Muse Spark 1.3
outcome: unresolved
date: 2026-12-27
---

Light metadata audit of PR #177 HEG2D/square_57_P_57_0_75 against research-stable
2.6.1 snapshot (verifier 5f3a27e; upstream v1.14.3 83528b6 unchanged; 2.6.1
`--heg-residuals` bands diagnostic not applicable to evidence classification).
No sampling, no cloned code run — GitHub API metadata audit only. Avoided
#115/#149 approved pair lanes.

- #177 open, head ab106d09 verified unchanged; checkpoint 48e54993... and code
  commit aa79241 match metadata and audit/followup/queue.csv
  (q04_combination=True, research_pair_passed=False).
- Entry -13,471.52+-0.15 uHa/e rests on Q-04 two accelerated first-sampler runs
  (65,536 each, pass, largest R-hat 1.0202), second sampler not run — not a
  2.6.1 standard first+second pair, despite README/metadata describing them as
  official-verifier runs (C++ fast kernel, digit-identical claim disclosed).
  Own-sampler -13,471.58+-0.65 superseded as entry energy. Invalid ext49 claim
  already corrected/withdrawn in place earlier; state/checkpoint unchanged.
- Listed Tanatar-Ceperley VMC -13,427.5 uHa/e (margin 44.0); projected FN-GFMC
  -13,473.5 remains below this variational entrant.
- No lower competing open entry found: #177 is the sole open entry on this
  instance, so it is a good full-pair candidate like #115/#149.
- No new PR opened (same-state duplicate adds no evidence now); #177 untouched.
  Retry: full 2.6.1/upstream first+second pair via
  `recheck.py 177 --dir runs/177-48e54993`, then NEW PR only, with cloned-code
  approval naming pin/operation.
