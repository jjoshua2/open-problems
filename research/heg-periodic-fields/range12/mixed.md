# Direct check of the coupled fields and the order response

The [test decision](fresh.md) selected Mixed. On the first 128 transfer set Ritz had gained .241 over Mixed in G but only .018 in C, below the preset .05 cut in both phases. Keep the signed combinations in the [paired results](matched.md).

## New trajectories

These use independent Refit-gradient guides with the 2,060-term Mixed factor in the actual acceptance law. Each size has eight jobs, two repetitions × two phases × two twists, 393,216 retained configurations. New local energies, µHa/e with one chain SE. The last column gives the largest pooled block SE for G minus C.

| N | G | C | G − C | Block |
|---:|---:|---:|---:|---:|
|[64](data/mixed64pool01.json)|−30078.376 ± .171|−30078.998 ± .173|+.622 ± .243|.266|
|[128](data/mixed128pool01.json)|−30066.770 ± .135|−30065.437 ± .134|−1.333 ± .190|.201|

At 64 the two repetitions gave +.679 ± .300 and +.565 ± .384. Twist 10 gave +.478 ± .350 and 11 gave +.767 ± .339. At 128 both repetitions (−1.313 ± .230 and −1.353 ± .302) and both twists (−1.173 ± .261 and −1.493 ± .276) favor G. The [independent chain reduction](data/verified.json) gives the kinetic and potential contributions to the gap. At 128 they are −64.43 ± 1.70 and +63.10 ± 1.72. At 64 they are −65.19 ± 2.33 and +65.81 ± 2.32. These nearly cancel. Their strong covariance is needed for the error on the difference between phases.

| N | Phase | Predicted Short → Mixed on Short | Measured on Mixed via price | With local Mixed energy | Kinetic residual B |
|---:|---|---:|---:|---:|---:|
|64|G|.602 ± .008|.624 ± .011|.570 ± .084|−4.39 ± 3.11|
|64|C|.473 ± .010|.472 ± .011|.407 ± .116|+1.28 ± 3.57|
|128|G|.609 ± .008|.591 ± .013|.581 ± .061|−3.09 ± 2.54|
|128|C|.483 ± .009|.468 ± .013|.389 ± .064|−1.75 ± 2.87|

The last two energy estimates use the same new paths. Short there always uses the Wide local energy with the integrated price of Short. All four changes are favorable even with the noisier new local estimate. The first 64 C repetition by itself failed the three-block-error rule on that noisier quantity.

**Limits.** The guided paths share a proposal mechanism with one arm of the earlier comparison. At 64, the first C twist 10 flags weak identities and a start split, the two G twist 11 jobs flag B or Bragg in time. At 128 the first G twist 10 flags price, G twist 11 flags the price identity and gains, and C twist 10 flags the paired price gain, all in time. The pooled local-minus-price differences at 64 are .054 ± .083 (G) and .065 ± .116 (C). At 128 they are .010 ± .066 and .079 ± .066. Warnings and all samples remain in the summaries. Check the [64](data/pointsmixed64_01.json) and [128](data/pointsmixed128_01.json) signed stencils and reconstruction of the conditional guide law. Four representative ordinary signed stencils at each size are in the [64](data/mixed64smoke.json) and [128](data/mixed128smoke.json) short tests.

| N | Min ESS fraction | Min sign | Max relative weight | Energy influence variance | Integrated time | Effective draws/s | Seconds | Peak KiB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|64|.529|.952|42.02|2553–3787|1.76–2.72|51–71|2966|219944|
|128|.602|.990|73.96|1290–1539|2.55–3.48|17–21|7025|335084|

## How far does the change reach?

The [order analysis](order12.py) uses the earlier Short paths at stride 16, with the same chain deletions for all three states. Fourier power is $|\rho_q|^2/N^2$. The fixed q column uses a quarter of the first reciprocal vector, which is commensurate at both sizes. The far column uses a pair-weighted crystal star minus its 30° rotation, 2.1–3.4 ideal spacings from each center. This annulus lies outside both field cutoffs. See [definitions](explore.md) and [all results including per-shell changes](data/order01.json).

| Mixed | First star | $q_{\min}$ | Fixed q | Nearby off-star power | Far change from Wide | Far change from Short |
|---|---:|---:|---:|---:|---:|---:|
|64 G|.024581 ± .000098|.000346|.001047|.022857|+.000045 ± .000017|+.000017 ± .000009|
|64 C|.088158 ± .000326|.000343|.001056|.019711|+.000482 ± .000039|+.000007 ± .000023|
|128 G|.012068 ± .000044|.000090|.000535|.011442|−.000012 ± .000016|+.000008 ± .000009|
|128 C|.076481 ± .000197|.000091|.000526|.009821|+.000520 ± .000034|+.000018 ± .000021|

From Wide to Mixed, the crystal has a small but resolved increase in outer alignment. From **Short to Mixed**, the four far changes are individually within two chain errors of zero despite clear energy savings. In the fluid the first-star power scales approximately as $1/N$ and remains close to the off-star power. The crystal retains a large separate peak. This supports local improvement within two different trial families. There is no independent evidence here for intermediate order. With full spin polarization the longitudinal spin density is fixed by the charge density. Testing independent spin order requires another sector.
