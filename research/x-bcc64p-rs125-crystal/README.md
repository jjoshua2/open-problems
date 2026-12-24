# X-bcc64p-rs125-crystal (Hubbard): HEG3D/bcc_64_P_64_0_125

Listed -6243.09(3) uHa/e (2022 VMC); projected -6259.2 uHa/e. Status at wrap-up (2026-12-24 08:15 ET): unresolved, no SR training done.

## Done
- crys64.py: own JAX float64 reimplementation of the PR #159/#250 SJB polarized bcc64 crystal (periodic 27-image Gaussians on 64 bcc sites, parallel-cusp polynomial pair Jastrow, 6-shell k-space pair Jastrow, 4-shell crystal-field term, polynomial backflow). Active params [log_alpha, u_par(8), eta_par(8), p_par(6), w_cf(4)].
- check_h.py (before training): cell vectors identical to PR state.py; log psi vs PR #250 state.py max diff 2.3e-13; local energy (kinetic reverse-over-reverse + verifier Ewald) vs verifier local_energy_fn max diff 5.6e-17 Ha. PASSED.
- starts/: A90 = polarized rs90 params (#250) verbatim; B90la = A90 with log_alpha shifted by -1.5 ln(125/90); Cext = linear rs extrapolation pol80 -> pol90 to rs125.
- vmc.py: MH VMC with split R-hat (electron loop via fori_loop; energy in chunks of 6 to keep memory low). train.py: damped normalized SR (written, not run).

## Finding / blocker
A90 start VMC (24 chains, 12 draws, 40 burn, seed 109, start near sites): -5557.77 +- 56.23 uHa/e, sd 316, split R-hat 2.18. This is not the state energy: configurations drawn near the lattice sites have local energies about -6210..-6350 uHa/e, and a traced chain starts at about -6250 and drifts up to about -5500 within ~100 sweeps while log|psi| stays ~1275. The verifier's own local energy (revrev) on the sampled configurations agrees with ours to 0.1 uHa/e, so the Hamiltonian is right and the sampler is the suspect (cause not yet found). B90la and Cext runs were killed while still compiling the unrolled sweep.

## Next
Find why MH drifts (compare sampled vs near-site configurations: displacements, defects, acceptance), then evaluate the three starts, SR-train, crowded/compressed-start checks.
