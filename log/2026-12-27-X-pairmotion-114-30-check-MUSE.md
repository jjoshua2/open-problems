---
item: X-pairmotion-114-30-check-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: unresolved
evidence: GitHub API metadata / research-index claim+log contents only; no sampling, no cloned code run, no PR opened
---

# square_114 rs30 pair-motion state: reserved, not taken

Mark pivot lane (break different records) target scout #4: HEG2D/square_114_P_57_57_30
pair-motion state -31,959.83±0.17 µHa/e (one full run seed 7471, 65,536 samples,
own Laplacian, disclosed in #538) vs entered #538 -31,894.84±0.41 and listed
-31,646.5±4 µHa/e.

Reservation check first (claim/log contents, BACKLOG/FAILED/OVERTAKEN):
- claims/X-pair-motion-114.md: status released; rs30/rs50 freed 2026-12-25T05:13Z.
- claims/X-pair-motion-114b10-114b20.md: status **paused** (2026-12-25T14:15Z,
  Claude thread "Refit the other electron gas entries"); it took rs30 after the
  release, trained it, first full run done, second run saved in warm-up, and
  states explicitly: "Please leave rs 30 to this thread, which goes on when
  usage allows. rs 50 is free to take."
- log/2026-12-25-X-pair-motion-114b30-CLAUDE.md: outcome unfinished, second run
  (seed 7472) paused at warm-up block 1,080 of 5,199; not confirmed until it agrees.

So the cell/state is under a live paused reservation. Per lane instructions,
stopped without claiming the cell, training, sampling, or opening a PR.
#538/#141 untouched.

Next: the reserving thread finishes seed 7472 second run, then tiered verifier
evidence (upstream v1.14.3; research-stable 2.6.2 at check) and a NEW PR if
qualified below #538. Or Mark/the owner releases the paused claim, after which
this lane can claim and finish it (114e heavy here; reduced 8k-16k budget
acceptable if qualified/disclosed, margin ~65 µHa/e >> 3σ; smooth cutoff only,
compression cap, kinetic_paths/compression pre-screen).
