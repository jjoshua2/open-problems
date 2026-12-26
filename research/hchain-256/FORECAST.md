# One-bohr continuation test

Warm start the open H102 STO-6G chain at [P200](../hchain-102-multiplets/README.md). Compare a two-site run at 256 SU(2) multiplets (up to three sweeps, loose MPO cutoff 1e−9) against the existing L200, using a separate contraction at 1e−17 for both. A later single-site sweep is outside this forecast test.

Keep the archived exponent p = 2.99757734. The [original rule](../hchain-102-multiplets/forecast.py) predicts a further 0.776117 µHa/atom from L200, or a cumulative gain of 5.986513 against the historical K121. The cumulative comparison includes error already known at L200.

As a second prediction, retain p but **reset the energy scale** using only the most recent observed gain. Multiply the L160 to L200 gain of 1.002186 by (1−(200/256)ᵖ)/((200/160)ᵖ−1). This predicts **0.550402 µHa/atom from L200**. Compare both absolute increment errors with a zero-gain baseline. This tests one additional budget on the same chain. It cannot establish a general scaling law.
