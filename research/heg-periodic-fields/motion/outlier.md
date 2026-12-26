# Audit one unusually influential translation

Research only. [The 64/30 two-batch readout](data/gap64r30R0R1.json) flags [crystal R1 twist 11](data/stats_mxC64r30R111.json) with a conventional weight over 6400 times the signed mean. The full conventional and bounded estimates remain in that readout. [outlier.py](outlier.py) diagnoses leverage on a recorded configuration. It does not generate a replacement energy, a new proposal for this one observation, or an independent confirmation of the sampled mean.

From the research root with the day bank, model, native libraries and CPU Torch available,

```bash
source motion/env.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
nice -n 18 python3 motion/outlier.py
# Optional check at the other twist
nice -n 18 python3 motion/outlier.py mxC64r30R110
```

The default key is `mxC64r30R111`. See `motion/data/outlier_mxC64r30R111.json` for the selected zero-based chain and step and the complete diagnostics. With `--no-oracle`, the script writes a separate `outlier_native_KEY.json` and leaves the independent check unverified. Each output contains the row with maximum absolute conventional weight and, if different, the one maximizing absolute first-order energy influence. Both selections are post hoc. Each sensitivity is for one observation alone.

## Exact proposal factorization

Work in scaled coordinates. The replay regenerates Philox arrays for the full bank in the original flattening order, including the random replacement of masked shifts. The sampled anchor index a is −1, 0 or +1. With coordinate X and shift h the three wavefunctions L, M, R are evaluated at X + (j − a)h/2 for j = −1, 0, +1, always in that order. The stored signs matter. A common translation leaves the potential unchanged. The kinetic energy uses the mean of the endpoint Laplacian ratios, with prefactor −500000/(N r_s²) in µHa/e. The balance subtracts the endpoint score dot product multiplied by the positive prefactor 500000/(N r_s²).

For primitive area A, Gaussian variance σ² = 2/(N p₀) per axis and Z = 2πσ²/A, let g be the wrapped Gaussian density relative to uniform cell measure. The conventional shift density is q = 0.97 g + 0.03. Write D = 0.04(L² + R²) + 0.92 M². The original [sample2.project](../day/sample2.py) bank stores w = LR/(Z q D). The constant Z cancels from signed ratios.

The largest possible absolute stored weight is bounded by 1/(0.03 × 0.08 × Z). The achieved fraction of this bound is a product of three factors in [0,1].

| JSON field | Factor | Meaning |
|---|---|---|
| `uniformPosterior` | 0.03/q | Probability of the uniform shift branch given h |
| `endpointPosterior` | 0.04(L² + R²)/D | Conditional endpoint mass at this shift and midpoint |
| `endpointOverlap` | 2\|LR\|/(L² + R²) | Near one if the endpoint magnitudes match |

A rare shift poorly covered by the Gaussian can yield a large projected product if both endpoints have appreciable and comparable amplitude while the midpoint is suppressed. This mechanism does not require a divergent endpoint kinetic energy. The sign of LR sets the direction of the norm contribution. An endpoint sign reversal brackets a spatial zero. The 33-point sign scan cannot exclude additional crossings. The [independent evaluator](oracle_motion.md) reports determinant singular values, log determinants and the common scalar remainder. This helps distinguish near-singular orbitals from collective suppression of the determinant even if all individual singular values are regular.

The [bounded law](../grid/bounded.py) has joint density proportional to Dᵦ = 0.65 g M² + 0.175(L² + R²). Hence the bounded weight on this same geometry is LR/Dᵦ and its magnitude cannot exceed 1/0.35. Compare it with **Z w**, the conventional weight in the same normalization. Their density ratio Dᵦ/(q D) describes how the two mixtures cover these coordinates. It is invalid to replace just this row by the bounded weight. If the corresponding `work/grid/shiftKEY.npz` exists, `actualBounded` replays its own shift and anchor on the original X. Its different random shift is part of the estimator.

## Contribution versus sensitivity

Let p = wᵢ/Σw be the selected row's signed share, eᵢ its energy and E the full signed ratio. The numerator contribution after division by total mass is p eᵢ. Its centered contribution is p(eᵢ − E). Deleting the observation changes the ratio by exactly −p(eᵢ − E)/(1 − p). The same formula applies to kinetic energy and balance. The diagnostic reports the row's shares of total squared weight and squared centered energy influence. These are descriptive statistics. They omit Markov-chain dependence.

For the complete R0/R1 panel, a change δ to one crystal job changes the fluid-minus-crystal gap by −δ/2 within the batch or within the twist, and −δ/4 in the equally weighted full panel. Only the original estimates have quoted chain errors. The deletion has no inferential status and cannot resolve the gap. A validated extreme observation is evidence about the sampling law and should remain in the primary result.
