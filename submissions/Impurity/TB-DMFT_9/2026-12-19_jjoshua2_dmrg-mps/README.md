# Exact-MPS DMRG on Impurity/TB-DMFT_9

The state is a matrix product state of bond dimension 1200 over the 30 spatial orbitals of the
instance (3 impurity + 27 bath, verifier ordering), optimized by two-site DMRG with U(1) charge and
U(1) spin conservation (20 sweeps, TeNPy, production driver `xcheck_impurity_tenpy.py` in the linked
code). Total electrons 38 in the required spin sector. The exported tensors are exactly real; the
distribution file stores them in float64 with lossless gzip+shuffle HDF5 compression — the tensor
entries are 94.6% exact zeros from the two U(1) symmetries, so the 862 MB dense file compresses to
49 MB with bit-exact content and is read transparently by h5py.

The convergence series is essentially exact: chi400/800/1200 improve superalgebraically and a
three-point exponential extrapolation puts the exact ground-state energy of the finite model at
-112.90428524415, only 1.4e-11 below this state's energy — the state is converged, not merely large.

## Measurement

Deterministic exact MPS contraction with the verifier's `op_verify.py mps-score` — no sampling,
sigma is null by construction. Two independent measurements (seeds 911/912 differ only in
contraction ordering noise) agree with each other and with the independent TeNPy contraction at
production time to 7e-11. Both scorecards and the combine output are in `log.txt`. The Impurity
exact-MPS route itself (`build_impurity_mpo` in `qrec_verify/mps.py`) is not yet in the upstream
verifier: the patch with its validation evidence is included in the linked code as
`upstream-impurity-mps.patch` and an upstream PR accompanies this submission. The patch validates
the MPO against independent TeNPy cross-checks for plain and spin-orbit instances, and the scored
energy reproduces the DMRG energy to 7e-11.

## AI involvement

The AI system (Devin, SWE-2.1 Max) ran the whole pipeline: prototype MPO construction and
validation, DMRG production, lossless-compression design, exact scoring and submission packaging;
the human directed strategy and reviewed.
