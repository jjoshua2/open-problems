# Results of the first two transfers

The same scaled coefficients, including their training centers multiplied by N/128, work on all eight different Refit parents in the [frozen test](predict.md). The **savings** do not follow the proposed fixed-state density equation. R0 and R1 are independent sampling repetitions. Both come from earlier work, so these tests are reweighting estimates. They do not constitute new absolute sampling. All entries use µHa/e and equal final twists with bounded translation.

## Savings and charge-state gaps

[Machine table](data/carried.json) · [Predictions at 31](data/predicted.json) · [Implementation](carry.py). Positive savings mean a lower energy. Signed gap is fluid G minus crystal C. Each Full gain over its own Refit and each incremental gain over Small clears three chain and maximum block errors in each separate repetition. This does not guarantee accurate absolute gaps.

| N | rs | Full saves on G | Full saves on C | Gap 10 | Gap 11 | Full gap | Gap block |
|---:|---:|---:|---:|---:|---:|---:|---:|
|64|30|3.496 ± .032|2.261 ± .030|−2.454 ± .333|−1.899 ± .303|−2.176 ± .225|.211|
|64|31|3.594 ± .029|2.208 ± .026|−.217 ± .287|+.319 ± .262|+.051 ± .194|.208|
|64|32|3.649 ± .033|2.180 ± .023|+1.969 ± .233|+1.577 ± .227|+1.773 ± .163|.192|
|64|33|3.545 ± .029|2.111 ± .030|+3.947 ± .273|+4.005 ± .238|+3.976 ± .181|.176|
|128|30|3.806 ± .032|2.407 ± .025|−3.774 ± .202|−3.714 ± .204|−3.744 ± .144|.150|
|128|31|3.767 ± .035|2.384 ± .027|−1.580 ± .199|−1.484 ± .225|−1.532 ± .150|.143|
|128|32|3.782 ± .030|2.308 ± .027|+.329 ± .165|+.460 ± .182|+.394 ± .123|.134|
|128|33|3.793 ± .033|2.208 ± .019|+1.764 ± .155|+2.257 ± .180|+2.011 ± .119|.127|

At 64/30 the [conventional failure](../motion/README.md) survives in the parent data. The independent bounded R2 Full comparison gives −2.295 ± .302, consistent with R0–1. Do not average the two translation proposals. Individual bounded C jobs R110 at 64/31, 64/33 and 128/31 show gain start splits, and 128/32 R010 has an energy time split. At 128/32 the gap misses three maximum block errors despite clearing three chain errors.

| N | Refit root | Small root | Full root | Paired Full shift |
|---:|---:|---:|---:|---:|
|64|30.377 ± .080|30.657 ± .075|30.934 ± .073|+.557 ± .027|
|128|31.051 ± .047|31.414 ± .047|31.818 ± .050|+.768 ± .028|

The paired shift uses the chain covariance of all three endpoint gaps. These are zeros of linear interpolation of r² times the gap between 30 and 33. For Full the 31 and 32 residuals are −.092 ± .249 and −.408 ± .217 at 64, +.046 ± .176 and +.066 ± .155 at 128. The substantial changes between sizes and between variational families limit the physical conclusion.

## Why a correct fixed-state equation can miss a transferred increment

The measured changes from Flex to Small in kinetic energy at 31 are **increases** of 3.550 and 4.763. The potential decreases by more. Holding the dimensionless states fixed thus predicts increasing savings with density radius in this interval. Actual Refit crystal savings fall with radius. These residuals are measured minus predicted Small gains and include source chain covariance.

| N | G at 30 | G at 32 | G at 33 | C at 30 | C at 32 | C at 33 |
|---:|---:|---:|---:|---:|---:|---:|
|64|+.020 ± .018|−.092 ± .018|−.212 ± .016|+.098 ± .021|−.213 ± .018|−.360 ± .022|
|128|+.156 ± .018|−.038 ± .017|−.104 ± .018|+.176 ± .018|−.146 ± .020|−.310 ± .016|

The constant comparison also misses, e.g. 128/33 C observed 1.751 ± .011 versus 1.905 ± .011. The observation that the parameters travel is stronger than the claim that their energy increments are equal. The changed parent distribution, correlations with the score and kinetic curvature all matter.
