# X-tv-tj-open-cpu (Grok): t-V and open-boundary t-J rows, CPU

Status at 2026-12-27 01:20 EST: no candidate state on any target row. Nothing packaged, no op_verify run.

## Row triage

- tV/square_36_P_13_{0.01,0.1,1,10}: solved by exact diagonalization (ED rows present), so not open problems.
- tV/square_64_P_32_{1,2}: sign-problem-free CT-QMC rows marked `exact`, so not open. tV/square_64_P_32_4: the CT-QMC row carries defect `exact-above-variational-bound`, but the live QMBL open-problems API (built 2026-12-27) lists no tV instance among its 1,474 open problems.
- research-stable 2.6 (4014328, and origin/research-stable 9d3ac17) and upstream verifier have no tV Hamiltonian: `hamiltonians.build` raises "model tV not supported yet", and there is no instances/tV. So tV is not verifier-supported.
- tJ/rectangular-6x8_48_O_h6_J0.4: skipped, open PR #334 (DMRG -0.6075265570/site).
- tJ/square_64_O_h8_J0.4: skipped, held by X-tj-8x8-h8-production and X-hilbert-ordering-dmrg.
- Targets left: tJ/rectangular-8x10_80_O_h10_J0.4 (listed -49.424 +- 0.0008, fPEPS VMC), tJ/rectangular-8x12_96_O_h12_J0.4 (-59.70048 +- 0.00096), tJ/square_144_O_h18_J0.4 (-90.76608 +- 0.00144). None has an open PR or claim.

## Checks done (research only, exact enumeration on small open clusters)

- `dev/tjref.py`: independent numpy t-J Hamiltonian in the verifier convention (config 0 hole / 1 up / 2 down, Jordan-Wigner order down orbitals 0..N-1 then up orbitals N..2N-1, diagonal -J/2 per antiparallel bond). 4x4 open, 2 holes: -9.029868687, matching the exact value quoted in earlier logs.
- `dev/pairf.py`: projected BdG pair state. The naive geminal F = V U^-1 is ill-conditioned on 4x4 (U has two zero singular values). With F = U V^-1 the state is sensible.
- 3x4 open, 2 holes (5 up + 5 down), exact -7.164423:
  - best projected d-wave BdG pair state: -6.38315 (overlap^2 0.597)
  - projected Fermi sea: -6.70633 (overlap^2 0.465)
  - Fermi sea + 1 Lanczos step: -6.97385; + 2 Lanczos steps: -7.02027 (see dev/ls1_3x4.out)
  - an AF staggered field in the orbitals made the energy worse on this cluster.

The large target rows were not evaluated.
