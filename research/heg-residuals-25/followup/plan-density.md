# Test a fixed correction at a different density

Do the features found at rs 40 survive a change of parent and density?
Use the [archived parents](density-inputs.json), #38 for the polarized
21-electron square at rs 30 and #50 for the 7+7 cubic cell at rs 60.
Keep the full frozen dimensionless coefficients **and the training centers**
of square.py and radial3.py. Use the new cell length L in every 2πh/L.
The adjustment is to log amplitude alone. No refitting or tuning.

Primary comparison for each cell is the full transferred correction against
its own parent. Evaluate both the gradient-cost and direct kinetic estimators
on the same independent parent chains. Require a benefit of two chain errors
in the pooled gradient-cost result, both move families in the same direction
and no significant contradiction by the direct check. Check the isolated
parent and candidate signs, amplitudes and both kinetic paths before credit.
Also retain weight overlap, chain diagnostics, halves and influence. These
are paired research comparisons, never standalone scores.

Use 64 chains × 1,536 draws per seed, 21 or 14 moves between samples. Seeds
380301 and 500301 use collective moves and 380302 and 500302 use single
electron moves. Report every run, including adverse transfers. Separately
inspect the h7 charge and h5 opposite-spin slopes of the unmodified states.
These are tests of the direction suggested by the other cells. They cannot
establish a universal law or thermodynamic-limit behavior.
