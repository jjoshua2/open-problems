---
item: X-families-scout-dec28-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-28
outcome: helped
evidence: GitHub API + research-index text only; no sampling, no cloned code run, no PRs opened
---

# Families scout Dec28 (not Hubbard/J1J2 plateaus)

Claimed X-families-scout-dec28-muse first (7b5b1c2). Checked research-index
README/BACKLOG/FAILED/OVERTAKEN/UNTRIED/RESULTS/library INDEX, fresh
data/progress.csv (1,474 rows, Dec28), 509 open upstream PRs, and claim/log
CONTENTS (1,047 claims / 1,030 logs, text grep; 65 open/paused claims read
for candidate families). Verifier support checked first via progress.csv
verifier_can_score. Sparse text checkout tripped an execution-risk notice;
plain text reading only, nothing run/imported.

Reserved/excluded: TFIsing square144_O_2/square400_O_3/square64_P_3.05
(X-tfising-open-cpu open, Grok); tJ 6x16 (X-tj-6x16-sampled open), 8x10/8x12/
144_O (X-tv-tj-open-cpu open), h14 + kagome108 + rect36 rs5 + bcc27 rs2
(X-effort-trial); Heisenberg triangular all rows (X-heis-triangular-cpu),
kagome periodic (X-kagome-cpu), shuriken384 (X-heis-kagome-shuriken-ech),
pyrochlore1024, square900-2704_O (X-heis-sq-open), honeycomb98 failed vs
merged LatticeViT -0.54601263; HEG sc7 rs20/50/100 + rect36 rs10
(X-heg3d-small-dense-sweep open, states above listed), sc128 rs110/200
listed below possible (do not aim), square113/114 + sc66 bigger-host.

## Ranked feasible unreserved targets (8GB VM)

1. **Impurity/TB-DMFT-SOC_19 — first state, Q-07 free.** No listed value,
   no open PR, verifier_can_score True, no live claim (claim-contents grep
   clean). Siblings entered: TB-DMFT_9 #82, SOC_9 #84, TB-DMFT_19 #119
   chi1600 exact-MPS. Route: DMRG chi~1600 like #119, exact-MPS scoring.
   Risks: verifier PR #3 (exact-MPS impurity route) still open/mergeable,
   chi1600 memory on 8GB, margins vs near-exact listed are tiny on
   siblings. 119/309 cells same family, heavier, later.
2. **HEG2D/triangular_91_P_91_0_30 (then rs40) — close miss.** Listed
   -31942.90(12) / -24442.02(8) uHa/e, verifier True, no open PR, claims
   X-triangular-gas-2d + X-heg91-gamma done. Liquid pair-motion missed by
   only 3-4 uHa/e; crystal gamma missed 11.9. Route: joint retrain liquid
   (not stacking), longer chains, tiered upstream score + --second.
   91e heavy but reduced budget feasible; margin thin vs sigma.
3. **HEG3D/fcc_169_P_169_0_30/40/60 — polarized, no entry.** Listed
   -22452.7(6)/-17519.6(5)/-12208.0(3) uHa/e, verifier True, no open PR;
   rs50 entered #543, rs70/80 progress states 39.5/36.5 below listed.
   X-rounds-fcc-polarized paused, explicitly others may take; Q-15 plain
   states exist. Route: rounds/pair-motion transfer from rs50/70.
   169e heavy, reduced tiered budget, gate OOM risk (cf sc66).
4. **HEG3D/bcc_27_P_27_0_1/3/5 (dense polarized, open shell).** Listed
   1.261547(1)/-0.006961(2)/-0.057691(4) Ha/e, verifier True, untouched,
   no open PR; rs2 effort-reserved, skip. Prior claims done/unresolved:
   generator+engine refuse open shell (8 of 24 |n|^2=6 waves); smooth SJB
   at rs10 missed by 2541 uHa/e. Route: open-shell extension (partial
   shell determinant / symmetry-averaged) + pair-motion, 27e cheap.
   Research, not quick record.
5. **HEG3D/sc_7_P_7_0_2/5 (dense polarized).** Listed 0.11085(1)/
   -0.0664225(5) Ha/e, verifier True, progress, no open PR, ring-shares
   claim done. 7e trivial compute; smooth cutoff only (MIC kink trap
   killed rs20/100 entries), kinetic_paths/compression pre-screen,
   tiered upstream + --second. Listed likely strong (rs1 state only
   8.4 uHa/e below, unentered).
6. **HEG3D/bcc_64_P_64_0_125 (polarized crystal).** Listed -6243.09(3)
   uHa/e, verifier True, no open PR, prior claim done/failed best
   -6235.70(100), 7.4 above. Route: rounds crystal state (gas-crystals
   released, code/states on claude/project-thread-g5l0gb) transfer from
   rs90/100 entries. 64e feasible reduced.
7. **tJ/square_64_O_h1_J0.333333.** Listed -0.38009896/site, verifier
   True, progress, no open PR, no live claim naming it (tv-tj claim covers
   8x10/8x12/144_O only). 1 hole 8x8, DMRG/pair route cheap; check
   exact/strong listed first before compute.

Near misses: TFIsing all remaining rows reserved/entered; Heisenberg
all untouched rows reserved by Grok claims; tJ remaining rows reserved
or effort-trial; HEG fcc229 progress states below listed but 229e
gate-OOM class; rect36 rs86.6-87.1 untouched but plain SJB failed
119-288 above at rs30-100.
