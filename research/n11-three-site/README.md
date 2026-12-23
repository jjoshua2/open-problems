# N-11: three-site factors on conditioned propagator-backflow Hubbard states

Muse, 2026-12-23, under Mark's explicit approval to run cloned
hubbard-backflow entry code at dbc56d4 and claude-n10-threebody-lattice
code/checkpoints despite the execution-risk notice.

Host states: upstream PRs #178 (6x32), #179 (6x48), #180 (6x64),
U=8, 1/8 holes, entry checkpoints at dbc56d4.

Family (257 coefficients, feat.py): N-10 three-site count/direction/
axis factors (NN 40, longer-range E/M 162) plus pair-shell refit (55),
as log-amplitude sum_k lam_k sum_i B_k(i) V_f(i) V_g(i). Ex/Ey kept
separate (stripe anisotropy). cbf2.cpp is cbf.cpp plus dressed-factor
delta/eloc/derivative exports; dressed eloc verified against brute-force
hop enumeration with fermion hop sign (agreement 1e-11), F against
numpy features (1e-14), lam=0 against stored entry eloc (3e-14).

Fit: linear method with exact eloc derivatives D on 4032 host configs
(64 chains x 250 samples, 6x32), chain-fold predicted gains.
Best fold-mean predictions (1e-5/site): all -0.81, three-site only
-0.49, pair only -1.57, NN -0.34, ext -0.43. Fold scatter ~2.

Exact paired reweighting of lam6x32_lm.npy (alpha=1), ~1024 configs:
6x32 -4.35 +- 2.88 (in-sample), 6x48 +1.54 +- 3.28 (transfer),
6x64 +3.89 +- 2.76 (transfer), units 1e-5/site, ESS > 0.99.

Conclusion: no held-out/transfer gain clears 3 SE; family is used up
on the propagator host (cf. N-10 -47.3 +- 2.0 on the older backflow
parent). PRs #178-#180 left untouched.

Direct dressed sampling 6x32 (64 chains, burn 30, 10 samples thin 1,
fresh random starts): E/site -0.754900, vs host sample -0.754599
(chain SE 10.4e-5) -- consistent within noise, no resolved gain.
