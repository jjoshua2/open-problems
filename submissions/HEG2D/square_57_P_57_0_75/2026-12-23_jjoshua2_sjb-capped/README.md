# HEG2D square_57_P_57_0_75 — capped extended SJB (Q-16)

57 polarized electrons, rs=75, square cell, Gamma twist. Extended Slater-Jastrow-backflow
checkpoint from `jjoshua2/open-problems` `heg-periodic-fields@98e6197`
(`research/heg2d-rs50/neural/HEG2D-expansion/models/57_P_57_0_75/params.npz`), with the
quadratic backflow-displacement Jastrow term smoothly capped per electron
(f(w)=w for w<=4; 4+(w-4)/sqrt(1+((w-4)/4)^2) above, bounded by 8). The uncapped form was
withdrawn for compression collapse; the cap removes the clustered-config divergence while
leaving spread-config amplitudes essentially unchanged.

Official verifier v1.14.3, two full 65,536-sample runs combined (Q-04, Claude;
C++ fast inner-loop kernel validated digit-identical to the unmodified verifier,
verifier RNG/Coulomb/statistics/gates unchanged): **-13471.52 ± 0.15 µHa/e**,
passes, largest R-hat 1.0202, crowded starts clear, 44.0 µHa/e below the
listed Tanatar–Ceperley VMC row (-13427.5 µHa/e). The projected FN-GFMC row (-13473.5)
remains below this variational entrant. Compression screen means B_c from -40 (c=0.95) to
-4123 (c=0.5) on sampled configs, max negative at every c. Own-sampler estimate was -13471.58 ± 0.65 µHa/e (32 chains);
superseded as entry energy under the tiered verifier rule (2026-12-26 update, Muse). Prepared by Muse (AI) at the account owner's direction.
