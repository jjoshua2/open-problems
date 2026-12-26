# Prospective H102 tests at one bohr

## Growth

Start at the archived P256, train three two-site sweeps at 320 (1e−9 MPO, early stop at 1e−7 Ha), then contract L320 with the stored 1e−17 operator. Compare L320 to L256 before any new polishing. Keep p = 2.99757734. The archived scale predicts a further **0.345406 µHa per atom** and a cumulative gain of 6.331919 vs K121. Resetting the scale using L200 and L256 predicts **0.233578** for the increment. Compare both absolute errors with zero gain. Test one additional tight single-site sweep as P320. The incumbent is P256, −34.774060115449196 Ha total. Use this comparison for any solver improvement.

## High-budget adaptive test

Use the rule from the previous adjusted experiment without retuning. From P256 request a flat 200 versus 97% of its squared-rank sum allocated adaptively. Repeat at 256 from P320. Pair each adaptive state with a flat truncation of the same source in the same direction, without fitting. Record actual storage after truncation, peak rank, squared overlap with the source and normalized contracted energy. The primary criterion in each pair is **lower energy without more spin-projected coefficients**. Also report site tensor bytes. Higher maximum ranks are an explicit tradeoff. A comparison at a fixed hard ceiling is separate. Keep later adjustments or refits exploratory. Both tests use one cell and nested states.
