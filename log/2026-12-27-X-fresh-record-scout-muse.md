---
item: X-fresh-record-scout-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: helped
evidence: GitHub API + research-index text only; no sampling, no cloned code run, no PRs opened
---

# Fresh new-record scout (after #595-602; prior targets reserved)

Checked: 497 open upstream PRs (live list, incl. all non-jjoshua2), research-index
README/BACKLOG/FAILED/OVERTAKEN/UNTRIED/RESULTS/HUBBARD, data/progress.csv
(1,474 rows), library/INDEX.md, and claim/log CONTENTS (1,986 files) — not
filenames. Claimed X-fresh-record-scout-muse first (57898be), tagged
Muse / Muse Spark 1.3. Note: sparse text checkout tripped an
execution-risk notice; nothing from it was run/imported/sourced, plain text
reading only. Grok's open claims now cover most untouched lattice rows
(kagome, triangular/square-open Heisenberg, shuriken384, pyrochlore1024,
SS all rows, J1J2 144-324 frustrated + striped100 + open144/P400, TFIsing,
tJ open, Hubbard open/peps/cpu-untouched 3 cells); Claude paused claims cover
square114/rs30, fcc Q-15, polarized-large-2d (113 rs20 explicitly free,
113 rs30 "stays with Muse" but Muse claims there are done/released).

## Ranked genuinely unreserved targets

1. **HEG3D/sc_66_P_33_33_1 — competitor-lowest.** Ole #206 0.570957±0.000018
   Ha/e vs our #145 0.571207, listed 0.5748: 250 µHa/e to beat Ole, 3,843
   below listed already. No live claim (Q-04-3d66-rs1, light-audit-206 done).
   Method: pair-amplitude/pair-motion dense-3D form that won sc14 rs0.1-2
   (#595-602) + refit at 66e/rs1, tiered verifier score + --second (margin
   vs #206 ~14 sigma of his bar, own sigma dominates). Traps: 66e cost,
   dense cusp/contact slope, compression cap, kinetic_paths pre-screen.
2. **Hubbard t'=-0.2, 1/8 holes: rectangular-8x20_160_P_70_8_t12_-0.2,
   10x16_160_P_70_8_t12_-0.2, 12x16_192_P_84_8_t12_-0.2** — listed
   -0.7433/-0.7434/-0.7440 per site, no open PR. Paused claim
   X-hubbard-tprime-0.2-cells explicitly frees 8x18/8x20/10x16/12x16
   (states exist in hubbard-coupling/tprime-0.2 + hubbard-wide/response);
   8x18 trained state expected -0.7418, above listed, skip first. Sibling
   gains: 8x16 #316 1,681 µ/site, 8x24 #317 920 µ/site below listed.
   Method: conditioned backflow + two-body response, tiered verifier.
   Traps: 160-192 sites heavy here, lattice burn-in, Hill tails.
3. **HEG2D/square_113_P_113_0_30 — competitor-lowest, no open entry of ours**
   (#358 closed/withdrawn). Yiannosste #155 -31,851.96±0.53 µHa/e, listed
   -31,821.5; our withdrawn state was -31,841.1±9.9, only ~11 µHa/e short.
   X-polarized-large-2d paused: 113 rs20 free to take over, rs30 left to
   Muse; Muse refit claims done/released. Method: iterated-backflow
   (69e rs30 state -31,956.5 ready/entered #444) carried to 113e rs30,
   or pair-motion; tiered verifier, --second likely (thin vs #155).
   Traps: 113e heavy, R-hat/burn-in, compression cap. Sibling free cell:
   113 rs20 iterated backflow vs entered #537 -46,224.54 (own record).
4. **Hubbard/square_36_P_24_4 — competitor-lowest, cheap.** Alkaplan #37
   0.148581(21)/site vs listed 0.149256(31); no open entry of ours.
   HFDS attempt failed far above (6.0658 total vs 5.37322) and is done —
   different route: conditioned backflow + two-body response (8x8 siblings
   won 1,549-2,792 µ/site vs listed; here need 675 µ/site vs listed to
   beat #37). 36 sites, feasible here. Traps: dense filling 24+24,
   particle-hole mirror sector, Hill tails, burn-in.
5. **Hubbard/square_64_P_14_4** — listed -1.07147806±0.0000102/site, no
   open PR, zero hits in claim/log contents. Same 8x8 response recipe;
   dilute 14+14 sector check first. Siblings: rectangular-4x16_64_P_28_8
   listed -0.766455(14), square_64_O_31_8 listed -0.53226028, also no
   claim/PR hits. Traps: closed-shell/sector, burn-in, tails.
6. **J1J2/square_100_P J2=0.4 (then 0.3/0.44/0.48/0.5/0.6)** — listed
   -0.524361/-0.556912/-0.51273/-0.50231/-0.4976939/-0.47839 per site,
   no open PR. Unreserved: Grok striped claim is J2>=0.7, tri100 claim
   (done, tie) covered only 0.45/0.55, sq144/256 claim is larger sizes.
   Method: projected pair + two Lanczos steps; 144-324 siblings gain
   ~310 µ/site at 0.4, but 100 at 0.45/0.55 tied, so expect small/tie.
   Traps: Hill tail <2, sigma unreliable, --second.
7. **J1J2/square_64_P J2=0.4/0.45/0.5/0.55/0.7/0.8** (0.6 reserved by
   X-effort-trial) — listed -0.525653/-0.511331/-0.498963/-0.48882/
   -0.522091/-0.57731, no open PR, no claim hits except effort-trial.
   Cheap 64 sites; pair+Lanczos or MPS. Listed likely strong at 8x8
   (effort-trial nets stopped ~0.4811 vs listed -0.481606 at 0.6).
8. **Impurity first-states: TB-DMFT-SOC_19, TB-DMFT_119/309,
   TB-DMFT-SOC_119/309** — no listed value, no entry, BACKLOG Q-07
   explicitly free to take. Deterministic DMRG route of #82/#84/#119.
   Traps: chi1600 at 19, 119/309 estimated days, entries wait on
   upstream verifier PR #3. Low feasibility here.
9. **Hchain/chain_50_O_R{1.4..3.6}_none** — 30-atom state run unchanged
   already 1.0-3.9 mHa/atom below listed (own sampling, X-hchain-free-space
   log), no open PR, claim plan covers only 10/30/Hsheet. Blocked:
   verifier R-hat gate fails >=50 atoms at 50 moves/sample; 200 moves
   cured it in test (1.020 vs 1.07-1.11) but needs upstream verifier
   change/report first. Not a quick record.

## Excluded as reserved/active (claim contents)
J1J2 square_324 (Grok X-j1j2-frustrated-196-324 + highL), square114/rs30
(Claude paused), SS square_144 J0.7 + all SS rows (Grok), TFIsing
square_64_P_3.05 (Grok), kagome/shuriken384/pyrochlore1024/triangular +
square-open Heisenberg (Grok), Hubbard square64 22_4/25_4 (Muse lanes
open), J1J2 square64_O bond reallocation (Muse open), effort-trial ten
cells, hchain basis-free 10/30 + Hsheet (Claude open), fcc Q-15 (Claude),
Hubbard 16x16 few-holes 118/120 (Claude paused, level with listed).
Near misses: Hubbard square_144_P_58_4 forecast tie -1.1078(8) vs listed
-1.107648, free but heavy; sc_128 rs110/200 listed values below possible
(do not aim); rect36 rs30-100 plain SJB failed 119-288 µHa/e above listed,
retry only crystal/pair-motion; Heisenberg honeycomb98 failed vs merged
LatticeViT -0.54601263.
