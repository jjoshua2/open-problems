# 29-electron density holdout

Before generating either target batch, use only the longer 29/30 from 26 for these estimates. Both target states use portable.generate, without target-size fitting. The model was chosen after analyzing the other sizes. With h = log(rs/30), c = (M,A,I,G), s = dc/dh, alpha = -sI/I, use exp(-alpha h) [c + h (s + alpha c)]. This continues each ratio to I linearly and the common scale exponentially. Compare against the simpler c exp(-4h/3). density_path.json long29 contains both forecasts with chain jackknife errors. Model error is unknown.

| rs | M | A | I | G |
|---|---:|---:|---:|---:|
|20|6.15 ± 2.40|−52.22 ± 6.61|58.38 ± 1.08|12.31 ± 8.54|
|40|−1.02 ± 1.19|−13.68 ± 2.70|23.55 ± .37|8.84 ± 3.83|

Expect I within 3 µHa/e in both, and lower pooled absolute error on the four M and A entries than common 4/3 rescaling. Report all eight deviations with independent errors. G is dependent. Secondary expectation is positive reciprocal plus quarter gain in each. No target baseline comparison. Use seeds 1766100 and 1766200 with 4800 warmup and stride 64, same rules as correction.md, 24 by 80, no restarts, no retries. Keep any flagged batch separate.
