# Exact-MPS DMRG on Impurity/TB-DMFT-SOC_9

Matrix product state of bond dimension 800 over the 30 spatial orbitals of the spin-orbit
instance (3 impurity + 27 bath, verifier ordering), optimized by two-site DMRG with U(1) charge
conservation (spin-orbit coupling breaks S_z; complex tensors, forkTPS Kanamori role assignment),
20 sweeps, TeNPy. Total electrons 36. Distributed with lossless gzip+shuffle HDF5 compression:
82.8% exact zeros from charge conservation, 818 MB -> 138 MB bit-exact.

## Measurement

Deterministic exact MPS contraction with the verifier's `op_verify.py mps-score` (no sampling,
sigma null). Two independent measurements agree to contraction-ordering noise; the scored energy
reproduces the production-time TeNPy contraction exactly. Requires the Impurity exact-MPS route
(upstream verifier PR quantum-many-body-leaderboard/verifier#3, already covering the spin-orbit
Kanamori conventions); the patch is included in the linked code.

## AI involvement

The AI system (Devin, SWE-2.1 Max) ran the full pipeline: MPO prototype, DMRG production,
compression, exact scoring, packaging; the human directed strategy and reviewed.
