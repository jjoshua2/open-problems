---
item: X-refit-37p75-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_37_P_37_0_75
outcome: helped
evidence: official verifier reduced runs, qualified warn
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/22
---

Tiered verifier confirmation of packaged PR #22 (entry quoted 4096-sample -13481.60 uHa/e fail R-hat; listed -13438.0). Checkpoint SHA verified; smoothness pre-screen pass ((r-Lc)^3 cutoffs, sin^2 periodic neural terms, smooth cap, no MIC kink). Official verifier (main 83528b6 + PR10 4aaaf93 + PR8 088e4d2): score seed 1 reduced 16384 -13480.54+-0.40 fail R-hat 1.0553 only; reduced 32768 **-13480.36+-0.31 uHa/e, status warn, qualified True**, 42.36 below listed, rhat warn 1.0324, modes warn, all physics gates pass incl kinetic_paths/compression. Modes warn so score --second seed 1 reduced 8192: -13480.47+-0.69 fail R-hat only, agrees 0.15 combined SE (first second attempt lost to runtime restart, rerun). PR #22 metadata/README/log/body updated in place to verifier energy, head c108e704, CI validate SUCCESS, mergeable. Note 37p40 #17 same lane unresolved (v9 path layer, 16384 stopped ~90 min). Workspace qmbl-refit-37p75-verifier-muse.
