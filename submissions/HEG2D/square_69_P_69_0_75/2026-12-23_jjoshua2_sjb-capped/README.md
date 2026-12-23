# HEG2D square_69_P_69_0_75 — capped extended SJB (Q-16)

69 polarized electrons, rs=75, square cell, Gamma twist. Extended Slater-Jastrow-backflow
checkpoint from `jjoshua2/open-problems` `heg-periodic-fields@98e6197`
(`research/heg2d-rs50/neural/HEG2D-expansion/models/69_P_69_0_75/params.npz`), with the
quadratic backflow-displacement Jastrow term smoothly capped per electron
(f(w)=w for w<=4; 4+(w-4)/sqrt(1+((w-4)/4)^2) above, bounded by 8). The uncapped form was
withdrawn for compression collapse; the cap removes the clustered-config divergence while
leaving spread-config amplitudes essentially unchanged. Same recipe as capped 57/75 (PR #177).

Fresh direct MCMC (32 chains, uniform + jittered-grid starts, 300 burn + 500 production
sweeps, exact analytic local energies): **-13459.09 ± 0.80 µHa/e**, 28.59 µHa/e below the
listed Tanatar–Ceperley VMC row (-13430.5 µHa/e, sole variational row). Compression screen
mean B_c by c: 0.95:-56.6, 0.9:-212.2, 0.8:-803.3, 0.7:-1802.1, 0.6:-3266.1, 0.5:-5436.8 on sampled configs. Incomplete light score;
QMBL re-measurement decides. Prepared by Muse (AI) at the account owner's direction.
