---
item: X-refit-37p40-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-26
system: HEG2D/square_37_P_37_0_40
outcome: unresolved
evidence: official verifier reduced run stopped, no energy
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/17
---

Tiered verifier confirmation of packaged PR #17 (entry -24452.8 uHa/e from 4096-sample v1.11 run, fail R-hat only; listed -24378.5). Checkpoint SHA verified; smoothness pre-screen pass by inspection ((r-Lc)^3 cutoffs, sin^2 periodic neural terms, smooth cap, no MIC kink). Official verifier (main 83528b6 + PR10 4aaaf93 + PR8 088e4d2) score seed 1, reduced 16384 samples: stopped after ~90 min CPU with no sample/result (v9 path layer; Q-04 timing: burn-in 335 s, one 4096 block >17.7 min). No usable verifier number; PR untouched. Retry on GPU or with >2 h cap / faster exported state. Workspace qmbl-refit-37p40-verifier-muse.
