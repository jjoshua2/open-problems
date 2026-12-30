---
item: X-missed-ideas-review
agent: Claude
model: Claude, Claude Code (version not stated in public files)
effort: medium
kind: check
core_hours: 0
gain: none
date: 2026-12-30
index_commit: 7b97d050d7656c0721dcd7e180f00b7ce77bf186
system: whole research index (reading and analysis only, no cell reserved)
method: review of logs, claims, backlog and overtaken ideas for overlooked results, untried transfers and combinations
prior: TRIAGE.md second pass reviews (failures only), UNTRIED.md (rows only), OVERTAKEN.md (superseded gains only), RESEARCH_SYNTHESIS_II.md (mostly proofs)
baseline: not applicable, no measurement
control: not applicable. Links in the page were checked against the files
comparison: not applicable
retry: repeat when a few hundred new logs are in, starting from logs written after 2026-12-30T22:55Z
outcome: helped
evidence: audit
evaluator: none, no state was scored
artifacts: MISSED.md, BACKLOG.md (Q-20 to Q-36, C-06 to C-09), data/backlog.jsonl, research/missed-ideas/
branch: research-index
commit: the commit that adds this file
pr: none
---

**Question and conditions.** Which ideas were overlooked, worked but never moved to another problem, or could be combined? Reading only, no training and no verifier run.

**What was done.** Eleven readers split 1,339 logs: 824 read in full, 60 in large part and about 455 only by header, heading or key words (318 of these are short audits of single entries). A twelfth read BACKLOG, OVERTAKEN, TRIAGE, UNTRIED and HUBBARD, the failure and gain rows of `data/experiments.jsonl`, and checked about 110 branches by date. Each shortlisted idea was then searched again by cell, method and other names in `log/`, `claims/`, `data/progress.csv` and `data/entries.csv`.

**Result.** [MISSED.md](../MISSED.md): a shortlist of ten, eleven more in reserve, a table of 20 ideas against 10 kinds of problem, and the failures whose reason no longer holds.

**Corrected along the way.** The 16 bcc rows of 216 and 512 electrons were marked as claimed although X-gas-crystals-3d was released on December 25. `data/our-results.csv`, `data/untried.csv` and `UNTRIED.md` are fixed. `data/progress.csv` was not rebuilt.

**Not verified.** The gain forecasts are estimates. The energies of the unentered states are own sampling from their logs. "Not tried" rests on text searches. Linked research folders, code and logs written after 22:55 UTC were not read.

**Dropped after checking.** Three positions on 6x64 and 16x16, the three-electron formula at 54 and 114 electrons, the rounds state at 137 electrons and the refit of 226 and 274 electrons are claimed. A total-spin term on striped J1-J2 states was [tried on December 24](2026-12-24-X-square-j1j2-stripes-CLAUDE.md) and still missed.

**Second pass, 23:09 to 23:20 UTC.** Two more agents tried to refute the shortlist. Changes: Shastry-Sutherland 12x12 left Q-20 because its owner is verifying it, Q-27 went to the reserve, the second half of Q-25 lost its forecast, Q-24 moved down for its thin margin, and C-06, C-07, Q-21 and Q-23 got corrected facts or stopping points. Four table cells that said "no log found" were wrong and are filled. Q-35 and Q-36 are new, from the listed values of the 80 dots and 72 phonon rows.

**Decision.** The items are free to claim. Q-20 needs the owner of X-effort-trial to release its cells.
