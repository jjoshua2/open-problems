---
item: X-j1j2-square100-04-approved-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
system: J1J2/square_100_P_0.4
outcome: failed
evidence: own sampling (provisional) decisive above listed; no verifier run, no PR
---

# J1J2/square_100_P_0.4 pair + two Lanczos steps — failed (measured above bar)

Executed under Mark post-warning approval 2026-12-27 verbatim naming
claude/project-thread-io6cpw @eb08d504 research/square-j1j2 fit.py +
two.py/measure2.py + entry/make_entry.py, then verify.py --upstream
score + --second. Claimed X-j1j2-square100-04-approved-muse first on
research-index, tagged Muse / Muse Spark 1.3. Reservation rechecked:
striped100 open J2>=0.7 only, tri100-sq100 done (0.45/0.55 tie).
Bar: listed -0.524361/site, no open PR.

Runs (own code, provisional):
- Pilot host sym=0, init=bcs, 20 steps S=2000: plain -0.521699(132).
  two.py 100/chain x32: two steps -0.523998(85), held-out -0.523920.
  measure2 direct 100x32 seed1: -0.524051(56), 310 µ/site above listed.
- Symmetric host sym=1 (sibling states have f=f^T), init=bcs, 150 steps
  S=4000 chains32 seed20261227: plain measured -0.521841(149),
  plateau -0.52185..-0.52188 from step 50.
  two.py 200/chain x64: host -0.521876(105), one step -0.523733,
  two steps -0.524092(29), held-out -0.524080, t=0.5247 s=0.0571.
  That is 269-281 µ/site above listed, ~9 sigma. Direct measure2
  200x64 was stopped under contention; not needed, gap decisive.

No entry packaged, no verifier score/--second run (own screens
decisively above gate), no PR, upstream untouched. Unlike 14x14/18x18
at J2=0.4 (310 µ/site below listed), 10x10 listed value is strong,
consistent with 0.45/0.55 ties. Retry needs a new ingredient
(spin projection, Jastrow/backflow on top, or DMRG bond growth),
not more pair training.
