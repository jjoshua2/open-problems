# Untouched 2D Hubbard rows, CPU Slater-Jastrow (X-hubbard-cpu-untouched)

Research only. No entry packaged, no upstream PR.

Rows (no open upstream PR, no live claim, not in X-effort-trial):
- Hubbard/rectangular-12x16_192_O_84_8, listed -0.72212 per site (MARCH neural VMC)
- Hubbard/square_256_O_112_8_t12_-0.2, listed -0.7097(1) per site
- Hubbard/rectangular-8x32_256_P_112_8_t12_-0.2, listed -0.742 per site (MARCH)

Engine: vmc.cpp, adapted from the open-boundary Slater-Jastrow code of X-hubbard-open-peps-vmc, with periodic boundaries and t' added. mf.py builds the mean-field starts with numpy.

Exact checks against the research-stable 2.6 Hamiltonian (exact_check.py, connected elements only, cells of at most 9 sites):
- 3x3 periodic, U=8: local energy max diff 4.9e-13; sampled -0.52867(127) and -0.52822(199) vs exact variational -0.528575
- 3x3 periodic, t'=-0.2: max diff 5.0e-13; sampled -0.58720(138) and -0.58865(103) vs exact -0.587697
- 2x3 open: max diff 4.6e-13; sampled -0.60665(56) and -0.60623(55) vs exact -0.606745
- 2x3 open, t'=-0.2: max diff 4.9e-13; exact -0.579032

Results (per site):
- 12x16 open: SR from AF mean field, 250 steps, direct sampling 19,200 samples per seed: -0.649381(287) seed 101, -0.649887(294) seed 202. Listed -0.72212. Above by about 0.072. Hill index of |E_loc - mean| 3.63 (k = sqrt(n), only 91 samples, rough).
- 16x16 open, t'=-0.2: SR checkpoint at step 163, one seed, 6,400 samples: -0.644587(521). Listed -0.7097. Still training.
- 8x32 periodic, t'=-0.2: SR checkpoint at step 158, one seed, 6,400 samples: -0.673271(974). Listed -0.742. Still training.

A one-step local-energy factor was started on 12x16 but is too slow (walker copy per connected hop) and the short runs were not thermalized; unresolved.
