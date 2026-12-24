# Completed exact finite-transfer results

All three direct warm calculations finished and exact-checker runs succeeded. Total measured numerical solve + exact verification ≈715.8s, one cloud CPU, peak RSS 1008060 KiB (~0.96 GiB). Exact witness files U6_600.npz, U4_600.npz, U2_600.npz (~2.3MB each), previous 300-step numerical proposals and warm state preserved separately. Each direct target had 600 warm steps; no no-wins among selected targets. All seven actual IDs in bounds.csv are existing registry rows, strictly stronger than prior ext28-derived floor. No accepted leaderboard or new variational claims.

- U/t=6 half-filled: exact −0.695931/site, prior −0.818596, improvement +0.122665; listed sign-free AFQMC center −0.65875; closes ~76.7% of prior gap. Solve 166.00s, exact 83.53s.
- U/t=4 half-filled: exact −0.890960/site, prior −1.073100, improvement +0.182140; listed center −0.860359375; closes ~85.6%. Solve 151.23s, exact 88.86s.
- U/t=2 half-filled: exact −1.179705/site, prior −1.327604, improvement +0.147899; listed center −1.16359375; closes ~90.2%. Solve 149.55s, exact 76.62s.
- U/t=−4 attractive actual 8×8 P IDs Nf25/28/32: exact PH-transferred −2.453460, −2.640960, −2.890960 (gain +0.182140 each).
- U/t=−2 attractive actual Nf28: exact PH-transferred −2.054705 (gain +0.147899).

The physical PH mapping used here is exact for even bipartite periodic nearest-neighbor Hubbard; certified half-filled balanced repulsive lower also lower-bounds imbalanced sector by SU(2). Every actual shifted row derives from lower direct proof plus exact rational constant only. Independent PH sign/stress and full PH momentum equalities rechecked; no dependence on AFQMC or reported energy for proof. No extrapolation to infinite system.

Selected prior floors from actual registry tracked in summarize.py; current official QMBL blob SHA and Nf per species checked in official_metadata.json. The direct exact calculations each ran once from fresh process and succeeded; root may independently replay the selected witness files with exact_finite.py, as documented. No duplicate replay here so CPU budget stays bounded. All jobs stopped.
