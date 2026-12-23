# DMRG on TFIsing/square_100_O_3

A matrix product state of bond dimension 384 over the 100 sites, in snake order. It was optimised by
two-site DMRG (TeNPy, 10 sweeps) in the basis where the Z2 parity is diagonal, with the parity
conserved, then rotated site by site to the verifier's S^z basis. The rotation is exact.

| | total energy | per site |
|---|---|---|
| this state | -316.998120742 | -3.169981207423 |
| target (DMRG: H. L. Dao) | -316.977000000 | -3.16977 |
| difference | -0.021121 | -2.112e-04 |

## Measurement

`op_verify.py mps-score` contracts the energy exactly, so there is no error bar. Both runs used an
unmodified qrec_verify v1.14.1 and did the full contraction; they agree. Since the contraction is
deterministic, the independent part of the second run is the sampling cross-check (z = +1.26 and
-1.19). The variance was not computed (`--variance no`). `log.txt` has both runs and the output
of `combine`.
