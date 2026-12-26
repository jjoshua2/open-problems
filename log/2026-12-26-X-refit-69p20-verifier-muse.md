---
item: X-refit-69p20-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_69_P_69_0_20
outcome: helped
evidence: official verifier (Q-04 full runs)
branch: submit-heg2d-69-P-69-0-20-transfer-joint-sr-20261219
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/137
---

**What I tried:** Metadata-first check: PR #137 still quoted own sampling -46277.59+-3.35 uHa/e ("Own sampling only, no full verifier run"), while Q-04 held two full official-verifier v1.14.3 runs for the unchanged ext49 state. Claimed first (8ccadc0) after searching FAILED/OVERTAKEN/BACKLOG, VERIFIER_AUDIT.md, library INDEX and claim contents (Q-04-69p20, X-refit-69p20-muse, X-refit-69p20-ext49-muse all done; X-polarized-large-2d paused with 69 rs20 done on its own entry #443). Pre-screen: checkpoint SHA-256 1149293d... and state.py SHA-256 782f2363... verified against metadata/audit checkpoints; smooth (r-Lc)^3 pair/backflow cutoffs, (1-r^2/Lc^2)^3 three-body cutoff, cos periodic shells, capped 0.5*tanh(w_i/0.5) crowding -- no MIC kink, no erf/asinh; kinetic_paths/compression pass in both runs.

**Result:** Verifier energy only (tiered rule): Q-04 two full runs, 65536 each, seeds 1649853165/2380663855, combined -46270.76+-0.52 uHa/e, both pass/qualified, largest R-hat 1.0083, seeds differ 0.51 sigma, 185.8 below listed variational -46085.0. All gates pass including kinetic_paths/compression/tails/modes; crowded starts some stay, negligible weight. Second sampler not run (margin >>3 sigma, tails/modes pass). Fast inner-loop kernel as in Q-04 scorecards (kernel_check max rel. kinetic diff ~3.8e-15; verifier RNG/Coulomb/statistics/gates unchanged). PR #137 metadata/README/log/title/body updated in place (head 064764e), CI validate SUCCESS, mergeable; state/checkpoint unchanged. Earlier own sampling superseded as entry energy, consistent within 2.0 sigma. Lower iterated-backflow PR #443 open for same cell; #137 left open, not closed.

**Checks skipped:** library/lib.py not run (cloned-content execution-risk); INDEX text search replicated, pushes via GitHub API. No new verifier run in this lane.

**Retry:** not needed unless state changes.
