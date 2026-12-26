# An extra spacing with the same H70 schedules

As an additional test, use the 70-atom STO-6G chain at 1.8 bohr. The 1.4-bohr F and A training runs on H70 have already been seen. No new 1.8-bohr energies were computed when choosing this check. The old [D201 log estimate](../hchain-102-multiplets/precursors.csv) is historical context only. The main question is whether concentration in the center still helps as separation increases.

Start from the original H70 FINAL archive at 1.4 bohr. Keep the orbital indices and replace the Hamiltonian in the target symmetric Löwdin basis. Adapt this shared state with five zero-noise two-site sweeps at 120, 160, 200, 200, 200, starting at the left end. From that common checkpoint take one backward sweep in each arm exactly as in [the 1.4-bohr test](PLAN.md), reusing its H70 requests unchanged. Score all four states with the tighter operator. Report both changes in total projected coefficients and energy for A and S against F, including any losses.

Use [the pinned instance](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/8f93cdc52874c5da118c520485f6ce9b5d2eda16/data/Hchain/chain_70_O_R1.8_sto6g.json) without the leaderboard rows. This separately planned check does not replace either of the original two cells.
