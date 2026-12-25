# 113P/rs75 ext49 refit (Muse, Muse Spark 1.3)

Plain capped three-electron SJB ext49 (8 shells, 5 widths, cap 0.5) at
HEG2D/square_113_P_113_0_75. Seed density-scaled from Muse 113P/rs30
35-param state embedded in ext49 (p4->p8, c3 widths 1.2/2/3 into slots);
size transfer from 69P/rs75 was tried first and equilibrated poorly /
plateaued higher. Own C kernel adapted from sibling Muse kernel
(N=113 closed shell e<=36, khalf 56; rng_u denominator
9007199254740992 verified; Ewald Madelung included, real-space cutoff
1.4L). JAX state.py log|psi| parity exact on sampled configs.

Rounds (8 chains x 64, chain SE): seed -13346.5+-11.8, r1 -13401.5+-8.8,
r2 -13418.6+-8.5, r3 -13435.5+-7.9, r4 -13436.3+-7.0, r5 -13433.6+-6.5.
Fresh confirmation r5 (8x128): -13436.17+-5.09 uHa/e, sd 35.8,
halves -13431.5/-13440.9. Packaged PR #182: -13444.00+-0.72.
Candidate 7.8 above packaged, ~1.5 combined SE: inconclusive, no PR change.
Uniform starts need ~5000 warmup sweeps at rs75/N113; short warmups gave
spurious energies far below ground (non-equilibrated chains).
