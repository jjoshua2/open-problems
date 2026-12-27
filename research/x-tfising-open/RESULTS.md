# X-tfising-open-cpu checkpoint, 2026-12-27 00:57 EST

Open upstream PRs on quantum-many-body-leaderboard/open-problems touching TFIsing square rows:
#160 square_64_O_3, #161 square_100_O_3, #162-164/#224/#227/#229-234 square_121_O_*, #278-285 square_441_O_*, #286 square_256_P_3.05.
No PR on square_144_O_* (h = 2.5, 3, 3.5, 4 are marked exact by Monte Carlo, so only h = 2 is open), square_400_O_3, square_64_P_3.05, square_441_O_4.
Earlier Q-19 logs: F-184 (12x12 h = 2 DMRG chi 1024: -346.9827747, 4.0e-6 above listed -346.98277872), F-185 (20x20 h = 3: -1272.76496(23) vs listed -1272.788; 8x8 P h = 3.05: -207.46534(2) vs -207.46509(13), 2.0 combined sigma).

Hamiltonian: H = -sum_<ij> sz_i sz_j - h sum_i sx_i, Pauli matrices (sz = +-1). Energies below are totals.

Method: the positive Jastrow + learned 7x7 filter state of research/tfising-dmrg (branch claude-q19-ising-20261223), started from the trained 21x21 states (open) or the 16x16 periodic state, optimised by stochastic reconfiguration (diag 1e-6, mu 0).

## square_64_P_3.05 (listed -207.465088 +- 0.000128)
Snapshot at training step 105, direct sampling, 512 chains x 48 sweeps:
- seed 101: -207.465389 +- 0.000034, diff -0.000301, own SE 8.8, combined 2.27 sigma, Hill(sqrt n) 6.84, variance 2.7e-5
- seed 202: -207.465345 +- 0.000033, diff -0.000257, own SE 7.7, combined 1.94 sigma, Hill(sqrt n) 6.89, variance 2.7e-5
Below listed, but under the verifier's 3 combined-sigma rule (listed sigma dominates). Same conclusion as F-185.

## square_144_O_2 (listed -346.98277872)
Training batch energies hover at -346.9826 to -346.9828 (batch SE ~0.00009), level with the listed DMRG value. Independent two-seed measurement of the step-58 snapshot still running at checkpoint.

## square_400_O_3 (listed -1272.788)
Measurement of the transferred (untrained) start still running at checkpoint. Not trained yet.

No entry packaged, no verifier run, no upstream PR.
