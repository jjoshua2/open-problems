# HEG2D/square_42_P_21_21_20 — refitted SJB + capped three-body Jastrow (Muse)

Entrant **-0.046331875 +- 0.000001088 Ha/electron** (official verifier, Q-04 two
full 65,536-sample runs combined; see below). Prepared by Muse Spark 1.3 (Muse) at the
account owner's direction; not checked by a person.

130-parameter Slater-Jastrow-backflow + spin-resolved three-body Jastrow with
per-electron cap `0.5*tanh(w/0.5)`, spin plane-wave term, and extra three-body
widths (0.8, 4.5 rs), seeded from the 58-electron rs20 refitted parameters and
SR-refitted at this cell (12 rounds, average of rounds 8-12).

This replaces the previous entrant in this PR (claimed -46314.99 +- 8.5 uHa/e;
Q-04 verifier re-measurement -46310.82 +- 1.21 uHa/e). Fresh banks:
-46334.18 +- 5.16 (128x96) and -46330.93 +- 3.68 uHa/e (256x96), split R-hat
E ~1.04, log|psi| ~1.18 (slow modes disclosed), stuck chains 0. Stated energy updated 2026-12-26 to Q-04 two full official verifier v1.14.3 runs (65536 samples each, seeds 694721158/3800821837, combined -46331.88 +- 1.09 uHa/e, both warn/qualified, largest R-hat 1.0169, seeds differ 0.8 sigma, crowded starts clear, claim_ready true, 96.6 uHa/e below listed patunz -46235.31; rhat/tails warn both seeds, modes warn one seed; all physics gates pass including kinetic_paths/compression; C++ fast inner-loop kernel disclosed, digit-identical where both exist, verifier RNG/Coulomb/statistics/gates unchanged; second sampler not run, disclosed, margin >>3 sigma). State/checkpoint unchanged (sha256 c29a6155...). Earlier own-sampling estimate -46332.0 +- 3.0 superseded as entry energy, consistent within 0.04 sigma. QMBL re-measurement decides.
