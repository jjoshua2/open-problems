# X-j1j2-striped100-cpu (checkpoint 2026-12-26 22:00 ET)

Energies per site, S.S units, own sampling. No row was beaten. Nothing packaged, no verifier run.

Rows: J1J2/square_100_P_0.7, _0.8, _1, _1.2, _1.5. None is in upstream/main results (95a3d91b2) or in any upstream pull request (open or closed) naming square_100_P. Listed per site: -0.519035, -0.57413, -0.6967, -0.82565, -1.02371. square_64_P_0.6 left alone (X-effort-trial).

## Hamiltonian check
J1J2/square_100_P_1: our bond list equals the v1.14.3 spin_lattice nn and nnn lists (the J2 = 1 comparison must use sets, since both couplings are 1). Local energy of a random striped-Marshall Jastrow vs v1.14.3 connected elements (Pauli / 4): max |dE| 3.6e-12 (total).

## J1J2/square_100_P_1 (listed -0.6967)
- Striped-Marshall sign (odd columns) times translation-invariant spin Jastrow, D2 classes, SR, 60 steps: host -0.688581 (from the Lanczos sample; training history ended near -0.6888). var/N 0.0413.
- One Lanczos step, reweighted: -0.693737. Above listed.
- Two Lanczos steps, reweighted: -0.928891(0.029933) is WRONG. The 3x3 matrix <B_k H B_l> is not symmetric (off-diagonal mismatch up to 900 in total units), and t = -8.08 is unphysical. (H^2 psi)/psi itself agrees with an independent Python recomputation to 1e-12, so the bug is in assembling the basis values B_l at neighbour configurations or in the H B_l contraction. Do not use the two-step number.
- Projected pair state, supercell 2x1, bcs2 start, 150 steps: -0.681874(0.000386). Continued with stripe=1, stag=0.3, 100 steps: -0.680366(0.000436). Both above the Jastrow host. Two Lanczos steps on these pair states were not run.

## Other rows
J2 = 0.7, 0.8, 1.2, 1.5 and the square_64 rows were not run.

## Next step
Fix the two-step assembly (check symmetry of <B_k H B_l>), then measure the corrected state directly on two seeds with the Hill index, then sweep the other J2 values.
