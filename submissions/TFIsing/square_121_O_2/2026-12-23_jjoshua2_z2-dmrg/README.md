# Parity-conserving DMRG on TFIsing/square_121_O_2

A matrix product state of bond dimension 768 over the 121 sites in snake order. It was optimised by two-site DMRG with a
small program written for this model, in the basis where the Z2 parity is diagonal and conserved, in single precision
(9 sweeps, bond dimension 64 to 768). Each site is then rotated to the verifier's basis, which is exact. The stored numbers
are rounded according to their weight in the state so that the file stays below 100 MB; this moved the energy by less than 1e-6 in the total.

| | total energy | per site |
|---|---|---|
| this state | -290.491972501 | -2.400760103317 |
| listed (full update: Lubasch, Cirac and Banuls) | -290.49196 | -2.40076 |
| difference | -0.000013 | -1.03e-07 |

The listed value is printed to five decimals per site, so it is known to about 5e-6. The difference here is smaller than that: the state is lower than the number as listed, and in physical terms the two agree.

## Measurement

`op_verify.py mps-score --variance no` (unmodified qrec_verify v1.14.3) contracts the energy of the file exactly, so there is
no error bar. Two runs with different seeds agree, and the independent part of the second is its sampling cross-check
(z = -0.26 and -1.30). The variance was not computed. `log.txt` has the DMRG sweeps, both runs and the output of `combine`.

## AI involvement

Claude Code chose the instance, wrote the programs, ran them on a CPU and scored the state. jjoshua2 set the goal and approved the submission.
