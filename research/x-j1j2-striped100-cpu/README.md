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

## Checkpoint 2026-12-26 22:56 ET

Two exact Lanczos steps on the striped-Marshall Jastrow, reweighted (32 chains). None is below its listed value.

| row | listed | host | one step | two steps |
|---|---|---|---|---|
| square_100_P_0.7 | -0.519035 | -0.512061 | -0.516621 | -0.517010(0.000354) |
| square_100_P_0.8 | -0.57413 | -0.568679 | -0.572153 | -0.572574(0.000260) |
| square_100_P_1 | -0.6967 | -0.688581 | -0.693737 | -0.694850(0.000358) |
| square_100_P_1.2 | -0.82565 | -0.817460 | -0.822184 | -0.823448(0.000435) |
| square_100_P_1.5 | -1.02371 | -1.012607 | -1.018456 | -1.020204(0.000432) |

Direct measurements of the J2 = 1 two-step state, seeds 101 and 202, were still running (about 19 min of CPU each under a load average near 20).

**C4 sum.** The first c4.py was wrong because libjas keeps one global lattice and Jastrow, so both orientations were the same state. Fixed by activating each orientation before evaluating it. At J2 = 1, reweighted: from samples of the column state, column -0.690141, row -0.692776, sum+ -0.690719, sum- -0.691319; from samples of the row state, column -0.686066, row -0.691278, sum+ -0.688341, sum- -0.690395. The median |psi_row/psi_col| is 0.14 and 8.0, so the two orientations overlap little and the reweighted sums are not reliable. No gain over the single orientation.

**Striped AFBCS pair state, J2 = 1.** BdG with a striped field h (-1)^x and singlet pairing (code/afbcs.py). Best untrained start -0.635(3). Trained by SR with supercell 2x1, 120 steps: -0.673174(0.000264), above the Jastrow host -0.6886 and above the earlier striped pair state -0.681874(0.000386). Not pursued to Lanczos steps.

No row beaten, nothing packaged, no verifier run.
