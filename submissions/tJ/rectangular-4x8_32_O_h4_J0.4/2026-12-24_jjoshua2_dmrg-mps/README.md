# Spin-symmetric SU(2) exact-MPS DMRG on tJ/rectangular-4x8_32_O_h4_J0.4

A matrix product state for the open 4 x 8 tJ lattice at J = 0.4, hole number 4 (28 electrons, N_up = N_dn = 14),
computed by spin-adapted SU(2) DMRG with `block2` and exported as a dense Sz-resolved MPS for exact verification.

**Method.** The chain ordering of the 2D lattice is the dominant accuracy lever for chi-limited tensor networks on
rectangles. We use a short-axis snake ("ysnake"): the chain traverses the short (width-4) axis so that the
perpendicular nearest-neighbour bonds span only ~4 chain sites. On this narrow rectangle this is worth ~1.75 mHa
over a compressed-hilbert ordering at the same bond dimension — larger than any achievable chi increase. The state
is converged with a thorough per-stage protocol (noise ramp 1e-3 -> 1e-4 -> 1e-5 -> 0 ending in clean sweeps at
every bond dimension) up to 1000 SU(2) multiplets; the chi-scaling flattens by chi700, so the state is near the
converged floor for this ordering. The reported energy is the exact expectation of the converged state (not the
last DMRG eigenvalue); for export the SU(2) tensors are Clebsch-Gordan-expanded to a dense Sz-resolved MPS of max
bond dimension ~3212.

The Hamiltonian and SU(2) export are validated two ways: converged 6x8 chi600 reproduces the incumbent
snake-D600 reference energy (-0.606286) exactly, and the export is lossless (the SU(2) expectation of a
converged state matches the verifier's exact contraction of the exported file to 1e-9). Code and checkpoint: https://github.com/jjoshua2/qmbl-artifacts (Apache-2.0).

## Measurement

`energy_per_site` is the exact contracted expectation, deterministic (sigma 0). Two independent
`op_verify.py mps-score` runs (seeds 1234, 5678) and `op_verify.py combine` are in `log.txt`; both measurements
agree exactly, and the stated energy in the file matches the contraction to the verifier tolerance.

The energy to beat on this instance is -0.5921438541 per site (DMRG matrix product state, yiannosste 2026-12-14, chi1500); the older VMC reference is -0.5905.

## AI involvement

An AI system (Claude Opus 5.6 / SWE-2.1 in Devin) chose the instance and ordering, wrote the DMRG driver,
exporter and verification harness, and ran them. A person approved the compute spending and the submission.
