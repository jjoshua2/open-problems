# X-j1j2-tri100-sq100-vmc (checkpoint 2026-12-25)

Research only, our own sampling with the projected-pair + second-order local-energy-factor code of
`research/weak-magnets` (branch `claude/project-thread-tnoj1t`) and the two-Lanczos-step code of
`research/square-j1j2` (branch `claude/project-thread-io6cpw`). Energies per site, S.S units (verifier totals are Pauli: E_Pauli = 4 E_SS).

## Checks
- All three rows: `!isSolved` and `verifierSupport` true (`scripts/targets.mjs`, upstream main f021cf7c3).
- J1 and J2 bond lists of our cells equal the v1.14.3 `spin_lattice` lists (`code/bonds_check.py`).
- Host local energies vs the v1.14.3 operator (NetKet connected elements, JAX entry state): max |dE| 1.3e-12 (S.S total) on 48 configurations for each triangular boundary choice (`code/le_check.py`).

## J1J2/triangular_100_P_0.125
Value to beat: merged #144 (scidis) -0.510976(17); QMBL listed variational -0.510721(5).
- Dirac host, boundary (1,1): -0.5022(4). SR training of f (200 steps, 202 parameters): -0.5026(3), no gain.
- Second-order factor, reweighted scan: -0.51127(18) (tuning sample, reads low).
- Direct, seed 11: -0.510671(119); seed 22: -0.510362(303); combined -0.510630(111): 3.1 SE above #144, level with the QMBL listed value.
- Polynomial two Lanczos steps, reweighted: -0.510865(169).

## J1J2/square_100_P_0.45 (listed -0.51001(1))
- trained BCS pair state -0.5080(1); two Lanczos steps, reweighted -0.510016(41).
- Direct seed 11 -0.510007(29), seed 22 -0.509868(105); combined -0.509997(28): tie.

## J1J2/square_100_P_0.55 (listed -0.48693(3))
- trained BCS pair state -0.4832(2); two Lanczos steps, reweighted -0.486974(132).
- Direct seed 11 -0.486877(59), seed 22 -0.486966(56); combined -0.486924(41): tie.

No state is more than 3 SE below its value to beat, so nothing was packaged or run through op_verify.
