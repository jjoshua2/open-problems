# DMRG on TFIsing/square_121_O_3

A matrix product state of bond dimension 512 over the 121 sites, in snake order. It was optimised by
two-site DMRG (TeNPy, 12 sweeps) in the basis where the Z2 parity is diagonal, with the parity
conserved, then rotated site by site to the verifier's S^z basis. The rotation is exact.

| | total energy | per site |
|---|---|---|
| this state | -383.825391595 | -3.172110674336 |
| target (full update: Lubasch) | -383.824100000 | -3.1721 |
| difference | -0.001292 | -1.067e-05 |

## Measurement

`op_verify.py mps-score` contracts the energy exactly, so there is no error bar. Both runs used an
unmodified qrec_verify v1.14.1 and did the full contraction; they agree. Since the contraction is
deterministic, the independent part of the second run is the sampling cross-check (z = +0.13 and
+0.88). The variance was not computed (`--variance no`). `log.txt` has both runs and the output
of `combine`.
