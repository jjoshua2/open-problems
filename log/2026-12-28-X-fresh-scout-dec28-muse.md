---
item: X-fresh-scout-dec28-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-28
outcome: helped
evidence: GitHub API + research-index text only; no sampling, no cloned code run, no PRs opened
---

# Fresh scout Dec28 (break different records, feasible here)

Claimed X-fresh-scout-dec28-muse first (9129914). Checked research-index
README/BACKLOG/FAILED/OVERTAKEN/UNTRIED/RESULTS, data/progress.csv (1,474
rows, Dec27 leaderboard data) + untried.csv, library/INDEX.md, claim/log
contents for candidate families via API (1022 claim files in tree; contents
fetched for all candidate-relevant claims), and 495 open upstream PRs vs
listed (competitor-lowest list). Sparse text checkout tripped an
execution-risk notice; plain text reading only, nothing run/imported.
Excluded: reserved (Grok triangular Heisenberg, kagome, J1J2 striped100
J2>=0.7, honeycomb98 J1J2, Hubbard open rectangles 12x16_O/8x16_O/10x16_O,
effort-trial ten cells incl. square_36_P_12_4, J1J2 square_64_P_0.6,
kagome108, triangular_64_P_0.125, rect36 rs5, bcc27 rs2), failed Dec27
(Hubbard 22_4/25_4/14_4, J1J2 square100 0.4, t' 8x20, 4x16), Grok Dec28
square100 frustrated 0.44/0.46/0.48/0.6 inconclusive ties, honeycomb98
Heisenberg failed vs merged LatticeViT -0.54601263, bcc27 open-shell
unresolved/failed, bigger-host unresolved (sc66/rs1, MPS D1100,
square113/114).

## Ranked feasible unreserved targets (~1.5CPU/8GB)

1. **HEG3D/sc_27_P_27_0_2 — finish lower unsubmitted state.** Listed
   0.09846(2) Ha/e, no open PR (rs1 is #534). Existing trained pair-motion
   state branch hubbard-x-sc27-polarized-pair-motion-20261224 @5bb795e,
   own sampling 0.0984247(46), 35.3 uHa/e below listed (1.7 SE own).
   Claim X-sc27-polarized-pair-motion done. Evidence needed: tiered
   upstream verifier score 16k + --second (margin thin vs sigma), kinetic/
   compression gates in scorecard, train more only if verifier misses.
   27e feasible here.
2. **Hubbard/square_50_P_21_8.** Listed -0.823276(32)/site, untouched,
   no open PR, no claim/log filename hits. 50 sites, 21+21, U8.
   Conditioned backflow + two-body response (U8 siblings won
   1,549-2,792 u/site vs listed at 8x8; 14_4/22_4 U4 plateaus warn).
   Check sector/shell first. Tiered verifier + --second.
3. **Hubbard/square_36_O_16_8** (then 17_8). Listed -0.6573063/site
   (17_8: -0.5599001), untouched, no open PR. 36 sites open boundary,
   cheap. Response/VMC route; DMRG width-6 torus/open failed at 1.3GB
   cap for 4x8/4x12 (different rows), so sampled state preferred.
   Tiered verifier + --second.
4. **J1J2/square_64_P J2=0.1/0.2/0.3, then 0.65/0.7/0.8.** Listed
   -0.633093/-0.594508/-0.558295; striped -0.498312/-0.522091/-0.57731.
   No open PR; only 0.6 effort-trial reserved. Cheap 64 sites, projected
   pair + two Lanczos steps. Warning: 10x10 frustrated ties/miss and
   8x8 listed likely strong; stop if first cell >3 sigma above.
5. **J1J2/square_100_P J2=0.1/0.2/0.3.** Listed
   -0.631365/-0.592982/-0.556912, no open PR, unreserved (striped100 is
   J2>=0.7, frust Dec28 was 0.44-0.6). Pair + two Lanczos; 0.4 failed
   270 u/site above, so expect hard; 100 sites feasible reduced.
6. **Hubbard/square_144_P_58_4.** Listed -1.107648(10), competitor
   scidis entry, forecast tie -1.1078(8), explicitly free (closed-shells
   claim done, not started). 144 sites heavy here; response rounds +
   tiered verifier. Lower priority feasibility.
7. **Impurity/TB-DMFT-SOC_19 (Q-07 free).** No listed value, no entry.
   First-state candidate but chi1600/days and verifier PR #3 pending;
   low feasibility here.

Near misses excluded: sc7 rs20/50/100 + sc27 rs30-90 polarized (refit
claims done, states above listed / WAP-net strong), rect36 (failed),
Hchain50 (verifier R-hat gate), tJ square144_O h18 (MPS memory),
Heisenberg square900+_O (DMRG listed strong, heavy).
