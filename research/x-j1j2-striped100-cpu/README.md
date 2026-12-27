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

## Checkpoint 2026-12-26 22:39 ET

**Bug fixed.** The two-step assembly evaluated neighbour configurations with W switched off, so W at the neighbours was 0 and the 3x3 matrix was not symmetric. Neighbours are now evaluated with W.

**Exact check, 4x4, J2 = 1, sparse Hamiltonian, 12,870 configurations.** Engine E_L matches exact to 3.6e-14, engine W to 1.9e-12. Assembled H is symmetric to 7.4e-16 relative, and assembled H and S match the exact Krylov matrices to 1.1e-15 and 0. Per site: exact ground -0.76846814, host -0.54110822, one step -0.67169899, two steps -0.71821971 (assembled and exact equal).

**J1J2/square_100_P_1 (listed -0.6967).** Corrected two Lanczos steps, reweighted: -0.694850(0.000358), t 0.2886, s 0.01694. That is 0.00185 above the listed value, about 5 jackknife SE, so not a win on the reweighted estimate. Direct measurements on seeds 101 and 202 were still running at this checkpoint. C4 sum psi_(pi,0) + psi_(0,pi) test still running, and it printed a divide-by-zero warning where the sum vanishes, so it is not trusted yet.

**Other rows, striped-Marshall Jastrow host only (measured, 32 chains):**

| row | listed | host |
|---|---|---|
| square_100_P_0.7 | -0.519035 | -0.512974(0.000364) |
| square_100_P_0.8 | -0.57413 | -0.566556(0.000509) |
| square_100_P_1.2 | -0.82565 | -0.816753(0.000589) |
| square_100_P_1.5 | -1.02371 | -1.012794(0.000670) |

Two Lanczos steps on these four hosts were still running. No row beaten, nothing packaged, no verifier run.
