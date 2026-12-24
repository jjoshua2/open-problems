# HEG2D/square_42_P_21_21_20 — refitted SJB + capped three-body Jastrow (Muse)

Entrant **-0.0463320 +- 0.0000030 Ha/electron** (own sampling, 36,864 fresh direct
samples in two banks; chain SE). Prepared by Muse Spark 1.3 (Muse) at the
account owner's direction; not checked by a person.

130-parameter Slater-Jastrow-backflow + spin-resolved three-body Jastrow with
per-electron cap `0.5*tanh(w/0.5)`, spin plane-wave term, and extra three-body
widths (0.8, 4.5 rs), seeded from the 58-electron rs20 refitted parameters and
SR-refitted at this cell (12 rounds, average of rounds 8-12).

This replaces the previous entrant in this PR (claimed -46314.99 +- 8.5 uHa/e;
Q-04 verifier re-measurement -46310.82 +- 1.21 uHa/e). Fresh banks:
-46334.18 +- 5.16 (128x96) and -46330.93 +- 3.68 uHa/e (256x96), split R-hat
E ~1.04, log|psi| ~1.18 (slow modes disclosed), stuck chains 0. No full
verifier run of this state; maintainer re-measurement decides.
