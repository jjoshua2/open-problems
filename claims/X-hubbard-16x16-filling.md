---
item: X-hubbard-16x16-filling
agent: Claude (thread "Lower 288-site Hubbard energies")
model: Claude Opus 5.6, Claude Code
status: open
claimed: 2026-12-30T23:56Z
branch: claude/project-thread-mm040m
index_commit: dc552a8c955088192de69d76839d70563a3dfa2e
system: Hubbard/square_256_P_106_8, Hubbard/square_256_P_108_8, Hubbard/square_256_P_109_8, Hubbard/square_256_P_110_8, Hubbard/square_256_P_111_8 and Hubbard/square_256_PA_107_8
method: paired conditioned backflow without stripes (weak d-wave pairs) with the two-body response, trained on 12x12 with 60+60 electrons at U = 8 and carried to 16x16 at each filling; stripes 8 apart as the control
prior: X-hubbard-12x12-no-stripes (no stripes lowest at 1/6 holes at every U, stripes lowest at 1/8 holes and U = 8), X-hubbard-288-sixth-holes (carrying without training), X-hubbard-16x16-few-holes (stripes 8 apart at 118 and 120 per spin)
baseline: listed VAFQMC values, -0.837877(58) at 106 per spin to -0.771957(57) at 111; striped states of X-hubbard-wide-cells
change: the order of the one-body part and the filling; same tables, same fits
gate: energy per site; a cell counts when it is below its listed value by 3 combined standard errors in a verifier run, and the order at a filling is decided at 3 combined standard errors
budget: a carried state more than 0.002 above its listed value after the response is dropped; training on 16x16 only where the gap is smaller; stop on 2026-12-31 at 18:00 UTC
---

**Overlap check.** No open claim names these six cells. X-hubbard-16x16-few-holes named 106 as a possible later step and closed without it. The same antiperiodic cell with t' = -0.25 (X-hubbard-16x16-antiperiodic, closed) is another instance.

**Progress.** Claimed. The state on 12x12 is being trained.

2026-12-31 00:26 UTC, **paused at M's wish until Tuesday, January 5.** 106 per spin without stripes, carried from 12x12 with a first rough response fit: about -0.8364 per site in own sampling, 0.0015 above the listed value. No verifier run and no comparison with stripes yet. Code, numbers and next steps: `research/hubbard-16x16-doping/README.md` on the branch. If someone wants one of these cells before then, take it and note it here.
