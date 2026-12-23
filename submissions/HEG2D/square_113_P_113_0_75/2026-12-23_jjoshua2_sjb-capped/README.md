# HEG2D square_113_P_113_0_75 — capped extended SJB (Q-16)

113 polarized electrons, rs=75, square cell, Gamma twist. Extended Slater-Jastrow-backflow
checkpoint from `jjoshua2/open-problems` `heg-periodic-fields@98e6197`
(`research/heg2d-rs50/neural/HEG2D-expansion/models/113_P_113_0_75_adapt/params.npz`), with the
quadratic backflow-displacement Jastrow term smoothly capped per electron
(f(w)=w for w<=4; 4+(w-4)/sqrt(1+((w-4)/4)^2) above, bounded by 8). The uncapped form was
withdrawn for compression collapse; the cap removes the clustered-config divergence while
leaving spread-config amplitudes essentially unchanged. Same recipe as capped 57/75 (PR #177).

Fresh direct MCMC (16 chains, uniform + jittered-grid starts, 300 burn + 500 production
sweeps, exact analytic local energies): **-13444.00 ± 0.72 µHa/e**, 19.50 µHa/e below the
listed Tanatar–Ceperley VMC row (-13424.5 µHa/e, sole variational row). Compression screen
mean B_c by c: 0.95:-127.1, 0.9:-486.5, 0.8:-1837.6, 0.7:-4178.9, 0.6:-7843.0, 0.5:-13601.8 on sampled configs. Incomplete light score;
QMBL re-measurement decides. Prepared by Muse (AI) at the account owner's direction.
