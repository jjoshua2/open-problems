# Follow-up budgets for Cross and Refit

The four interior cells completed before this note. Preserve both score files, both projection estimators and the 64/30 failure. The first ring commutator test missed its absolute tolerance of 2e−15 by 1.31e−16. [Trace](data/ringRoundoff.txt). The analytic value and 16-point grid are unchanged. A 32-epsilon absolute bound on the average passes. The exact potential contrast on the ring is 1/34.

Use the remaining four-core allowance sequentially. The priority is independent tests of the kinetic balance, including 64/31 in view of the raw Refit residual. The new 64/31 [test](refitguide.md) uses seeds from repetitions 21,22 and 4096 draws. This is a post-hoc diagnostic with new chains. Retain the [older 128/31 plan](extension.md), including the reserved two guide repeats. Cross and Refit are different trials.

**Moving nodes.** Freeze the already fitted Flex, scalar and half variants before any A draws. Sample the full Flex trials at both final twists. Use two fresh 12-chain HMC batches A0,A1 of 2048 per chain after the original warm-up and a [signed comparison](three.md) on 1024 positions per chain at each endpoint. This uses the same number of positions from each proposal after systematic subsampling. X3 vs A0 and X4 vs A1. Test whole gains and increments over the scalar separately. Positive is better. Show each repetition and a pooled error. Reserve the half step for future work. Do not switch to it after seeing a trial miss.

**Prediction.** Score the matched Fourier increment on both full R stages at all seven targets, then self-check the 128/31 source. Use [the registered structural contrast](star.md) on X and extend to R as time allows. Derivatives, covariance and scaling comparisons on the completed R panel are descriptive. No model selection on those four new interior energies.

## 64/30 independent repeat

The 64/30 conventional R0+R1 projection failed overlap. Neither arm is retrained. Measure both final twists on R2 using the crowded-start Langevin sampler at the two previously fixed scales, with 12 chains × 8192. Primary for this follow-up is the bounded gap, checked against the original bounded result, also reporting the conventional gap. Preserve R0+R1, the frozen forecasts and the original outlier exactly. Agreement within two joint errors with both twist signs aligned supports replication. Insufficient precision on R2 alone remains inconclusive. Do not replace this batch or add it to the old forecasts.

## Independent 64/31 tail check

The first Mobile pair increased observed tail visits and agreed with the gradient guide. If ten or more minutes are available after the X5–A2 test, repeat the 64/31 Mobile design with disjoint seeds 2 and 3 and the same count. No change to step sizes, selection threshold or models. Compare equal-twist $P(q>30N)$ with the guide and the original direct chain occupancy, reporting if agreement with the guide fails at two combined errors. This tests Mobile separately. The guide and original chains are shared between these contrasts. Preserve direct energy and unbounded B diagnostics regardless of sign.
