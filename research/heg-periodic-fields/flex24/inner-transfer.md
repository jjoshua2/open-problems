# Independent parent-law test for the shorter range

Follow the [second-step plan](inner.md). The fluid training prediction is available. Both the new held-out energies and all tests at 32 are unseen for this second factor. The original Wide results are known. Use all 64 and 128 R0–R1 jobs at 32, both twists, bounded signed shifts throughout. This is a transfer to Refit parents at both sizes, and to a different cell at 64. Previous R paths are independent of the Wide trajectory IDs. Do not transfer parent parameters across cells.

Carry each angular field in its own units, including the new scale s=.72. Multiply each centering constant by N/128. Preserve each cap and the trained fluid and crystal coefficients. For a repeat with Wide on R use the previous kernel, including the tanh derivative. With O the uncapped features and c the scaled center, the total multiplier over Refit is

    Jtot = .9 tanh((O1·v1−c1)/.9) + .45 tanh((Os·vs−cs)/.45).

In the kinetic price K|∇Jtot|² the two gradients must be added **before squaring**. Measure the cross term separately. On the 128 Wide paths the parent already contains the first factor. Only the second gradient enters the additional price there. These give independent tests of both the integration by parts and the sampling. Compare the absolute and paired estimates separately. On the same R paths retain the scalar-rescaling control and the literal Wide replay. Check that the latter reproduces the old table before interpreting the extension. Use the two earlier R batches separately, 12 × 8,192 states per job. This is a finite-cell test of how robust the opposite signs at 32 are to another matched change. No new thermodynamic or record criterion.
