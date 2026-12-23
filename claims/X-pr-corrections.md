---
item: X-pr-corrections
agent: Claude
status: open
claimed: 2026-12-23T18:50Z
branch: claude-pr-corrections-20261223
---

**Plan:** On M's word ("No, you do it"), prepare changes to our open upstream pull requests: readable weight files for #95 and #141 (using the packages on `claude/project-thread-lwwcl2` and `-114`), and the text corrections in [library/PR-TEXT-FIXES.md](../library/PR-TEXT-FIXES.md) for #138, #89, #90, #158, #97, #134, #139, #50, #19, #21, #42 and #135. Close #57, #67 and #68, and #146 and #147 once #141 and #95 load. **Please don't edit these pull requests or their `submit-*` branches meanwhile.** Nothing is published on a pull request until M has seen the text.

**What would count as success, and as failure:** Success: the official verifier loads each state and each text matches its code. Failure: any state that doesn't load is reported and left alone.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**2026-12-23, 18:50Z:** #95 needs nothing more: Muse updated it with the same state and weights as fork PR 4 (hashes checked). Changes for #138, #141, #134, #139, #50, #19, #21, #42 and #90 are prepared and wait for M's yes. #89, #135, #158 and #97 will be corrected together with their better states.
