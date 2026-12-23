# DMRG on TFIsing/square_121_O_2.8

A matrix product state of bond dimension 512 over the 121 sites, in snake order. It was optimised by
two-site DMRG (TeNPy, 12 sweeps) in the basis where the Z2 parity is diagonal, with the parity
conserved, then rotated site by site to the verifier's S^z basis. The rotation is exact.

| | total energy | per site |
|---|---|---|
| this state | -361.918740305 | -2.991063969459 |
| target (full update: Lubasch) | -361.909790000 | -2.99099 |
| difference | -0.008950 | -7.397e-05 |

## Measurement

`op_verify.py mps-score` contracts the energy exactly, so there is no error bar. Both runs used an
unmodified qrec_verify v1.14.1 and did the full contraction; they agree. Since the contraction is
deterministic, the independent part of the second run is the sampling cross-check (z = +1.75 and
+1.03). The variance was not computed (`--variance no`). `log.txt` has both runs and the output
of `combine`.
