# DMRG on TFIsing/square_121_O_4

A matrix product state of bond dimension 384 over the 121 sites, in snake order. It was optimised by
two-site DMRG (TeNPy, 12 sweeps) in the basis where the Z2 parity is diagonal, with the parity
conserved, then rotated site by site to the verifier's S^z basis. The rotation is exact.

| | total energy | per site |
|---|---|---|
| this state | -498.605973053 | -4.120710521099 |
| target (full update: Lubasch) | -498.605910000 | -4.12071 |
| difference | -0.000063 | -5.211e-07 |

## Measurement

`op_verify.py mps-score` contracts the energy exactly, so there is no error bar. Both runs used an
unmodified qrec_verify v1.14.1 and did the full contraction; they agree. Since the contraction is
deterministic, the independent part of the second run is the sampling cross-check (z = +0.61 and
-1.43). The variance was not computed (`--variance no`). `log.txt` has both runs and the output
of `combine`.
