# Spin-symmetric SU(2) exact-MPS DMRG on tJ/rectangular-6x8_48_O_h6_J0.4

A matrix product state for the open 6 x 8 tJ lattice at J = 0.4, hole number 6 (42 electrons, N_up = N_dn = 21),
computed by spin-adapted SU(2) DMRG with `block2` and exported as a dense Sz-resolved MPS for exact verification.

**Method.** The chain ordering of the 2D lattice is the dominant accuracy lever for chi-limited tensor networks on
rectangles. We use a short-axis snake ("ysnake"): the chain traverses the short (width-6) axis so that the
perpendicular nearest-neighbour bonds span only ~6 chain sites, which measurably outperforms both the long-axis
snake and generic space-filling curves on narrow rectangles (our control experiments reproduce the incumbent
snake-D600 reference -0.606286 exactly under this ordering). The state is converged with a thorough per-stage
protocol (noise ramp 1e-3 -> 1e-4 -> 1e-5 -> 0 ending in clean sweeps at every bond dimension) up to 1000 SU(2)
multiplets. The reported energy is the exact expectation of the converged state (not the last DMRG eigenvalue,
which is optimistic); for export the SU(2) tensors are Clebsch-Gordan-expanded to a dense Sz-resolved MPS of max
bond dimension ~3300. The contraction cost (1620 Tflop, 12.9 GB) is within the verifier's default size limits.

The Hamiltonian and SU(2) export are validated two ways: converged 6x8 chi600 reproduces the incumbent
snake-D600 reference energy (-0.606286) exactly, and the export is lossless (the SU(2) expectation of a
converged state matches the verifier's exact contraction of the exported file to 1e-9). Code and checkpoint: https://github.com/jjoshua2/qmbl-artifacts (Apache-2.0).

## Measurement

`energy_per_site` is the exact contracted expectation, deterministic (sigma 0). Two independent
`op_verify.py mps-score` runs (seeds 1234, 5678) and `op_verify.py combine` are in `log.txt`; both measurements
must agree exactly, and the stated energy in the file matches the contraction to the verifier tolerance.

The energy to beat on this instance is -0.6062777596 per site (DMRG matrix product state, yiannosste 2026-12-14); the older VMC (fPEPS) reference is -0.60398.

## AI involvement

An AI system (Claude Opus 5.6 / SWE-2.1 in Devin) chose the instance and ordering, wrote the DMRG driver,
exporter and verification harness, and ran them. A person approved the compute spending and the submission.
