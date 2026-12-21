# Exact-MPS DMRG on Impurity/TB-DMFT_19

The state is a matrix product state of bond dimension 1600 over the 60 spatial orbitals of the
instance (3 impurity + 57 bath, verifier ordering), optimized by two-site DMRG with U(1) charge and
U(1) spin conservation (20 sweeps, TeNPy, production driver `xcheck_impurity_tenpy.py` in the linked
code). Total electrons 78 in the required spin sector. The distribution file stores the tensors in
float64 with lossless gzip+shuffle HDF5 compression; the tensor entries are dominated by exact zeros
from the two U(1) symmetries, so the multi-GB dense file compresses to 204 MB with bit-exact content
and is read transparently by h5py.

The convergence series chi400/800/1200/1600 follows a power law E(chi) = E_inf + C chi^-p with
p approximately 6; a fit validated on TB-DMFT_9 (where the chi-infinity limit is independently known
to 1.3e-10) extrapolates the exact ground-state energy of the finite model to roughly
-224.3360713140, about 9e-9 below the energy of this state. This state improves on the published
variational benchmark (varbench methods, DMRG, -224.33607130480158) by 1.5e-9.

## Measurement

Deterministic exact MPS contraction with the verifier's `op_verify.py mps-score` — no sampling,
sigma is null by construction. Two independent measurements (seeds 910/911 differ only in
contraction ordering noise) agree exactly with each other and with the independent TeNPy contraction
at production time (-224.3360713063006, production variance 2.8e-8). Both scorecards and the combine
output are in `log.txt`. The Impurity exact-MPS route itself (`build_impurity_mpo` in
`qrec_verify/mps.py`) is not yet in the upstream verifier: the patch with its validation evidence is
included in the linked code as `upstream-impurity-mps.patch` and an upstream PR accompanies this
submission. The patch validates the MPO against independent TeNPy cross-checks for plain and
spin-orbit instances.

## AI involvement

The AI system (Devin, SWE-2.1 Max) ran the whole pipeline: prototype MPO construction and
validation, DMRG production, lossless-compression design, convergence-series analysis, exact scoring
and submission packaging; the author supervised.
