# DMRG on TFIsing/square_64_O_3

A matrix product state of bond dimension 384 over the 64 sites, in snake order. It was optimised by
two-site DMRG (TeNPy, 10 sweeps) in the basis where the Z2 parity is diagonal, with the parity
conserved, then rotated site by site to the verifier's S^z basis. The rotation is exact.

| | total energy | per site |
|---|---|---|
| this state | -202.508734971 | -3.164198983927 |
| target (DMRG: H. L. Dao) | -202.507700000 | -3.1641828125 |
| difference | -0.001035 | -1.617e-05 |

## Measurement

`op_verify.py mps-score` contracts the energy exactly, so there is no error bar. Both runs used an
unmodified qrec_verify v1.14.1 and did the full contraction; they agree. Since the contraction is
deterministic, the independent part of the second run is the sampling cross-check (z = -1.05 and
-1.24). The variance was not computed (`--variance no`). `log.txt` has both runs and the output
of `combine`.
