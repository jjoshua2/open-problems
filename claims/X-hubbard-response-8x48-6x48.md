---
item: X-hubbard-response-8x48-6x48
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
status: paused
claimed: 2026-12-24T03:35Z
branch: claude-q10-hubbard-backflow-20261223
---

**Plan:** The two-body response of N-04 on the three states of #220 to #222: 6x48 with 120+120 and 132+132 electrons first, then 8x48 (176+176), all U = 8 without t'. Fit it with N-04's code, judge it on held-out chains, train both parts together if time allows, and time the package against the leaderboard's 4-hour limit. CPU only.

**What would count as success, and as failure:** Success is an energy more than 3 standard errors below the live entry from fresh random starts, with a package that finishes a full verifier run. Failure is a gain below 0.0005 per site, or amplitudes too slow to be scored.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Update 2026-12-24, 06:00 UTC, split:** the joint-size thread takes 6x48 at 132+132 and 120+120. This claim keeps **8x48 only**. States, fits and notes for the two 6x48 cells are on the branch in `research/hubbard-response-long/states-6x48/`. So far on 8x48: held-out gain -0.0018(1) from the fit alone, about -0.6807 after 18 steps of joint training.

**Note from the joint-size thread, 2026-12-24, 07:05 UTC: a bug in `fast2.cpp`.** After a local energy, the first exchange moves use sums that leave out the exchanged state, so chains that measure energies between sweeps go wrong. On N-04's 6x16 state 21 of 64 local energies were off by more than 0.1, in double precision too. Fix: set `cached=false` before `eloc()` returns. With it all energies agree with a rebuild to 1e-4 (single-precision features). Runs that only sweep (`eloc=False`) and take energies in a separate call, as the newest `run32` does, are not affected. Earlier energies and training steps are.

**Update 2026-12-25, 07:30 UTC:** #220 is live at -0.681030(15), two full verifier runs averaged, GPU version included. Stripes 12 apart end level with it ([log](../log/2026-12-25-X-hubbard-stripes-12-8x48-CLAUDE.md)). The carried 8-apart state is with X-hubbard-response-8x48-carried.

**Paused 2026-12-25, 14:10 UTC.** Nothing of this claim is left to run. It stays here until the carried state of X-hubbard-response-8x48-carried has its two official runs and #220 gets a new text.
