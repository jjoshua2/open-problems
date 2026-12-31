# Three fixed, matched batches at 128 and radius 33

[Reservation](https://github.com/jjoshua2/open-problems/blob/research-index/claims/X-heg-three128.md) · [original repeat schedule](../dilation33/next.md) · [short results](../dilation33/shortC.md)

The user requested the previously planned repeats. This note fixes diagnostic details after the first fluid smoke checks, before any production card. Native double precision, original launcher at 9ee125e026a70e7ae0612a802832164910ef8adf, both final twists 10 and 11. Eight all-up chains per job, each retained for 4096 cycles after 4096 burn, 96 extra initialization moves. Four uniform and four ordered starts. No training on the repeats. Three batches indexed 1 to 3. CPU mask 16,18,20,26, nice 19, 10 GB combined cap. No GPU. No QMBL row.

## Confirm the amplitude correction

Use the [existing rules](../dilation33/next.md). Compute each ratio in each batch and twist separately. Use equal weights for batches and twists, retain both individual twists and all batch rows. Do not assign inverse error weights. Within each card delete each chain from all signed denominators together. For independent jobs combine variances with weights squared. Also report common block errors up to 2048, including 512 for comparison with the short run. Preserve the historical Local energy and its uncertainty once when forming the independent saving. Do not pool historical data or use training estimates to pass the test.

The price saving must exceed .01 µHa/e and three chain and maximum common-block errors on the new data alone. Preserve the paired raw result, weak identities and independent raw difference on the same scale. No win if diagnostics call the comparison into question. Inspect influential draws and signed tails. Never infer absolute energy precision from the paired saving. The gap means G minus C in µHa/e. The phase comparison needs three errors with clean controls and cannot establish bulk ordering.

## Test the short crystal warning

Let T denote the signed mean endpoint kinetic, H the gradient cross term and B = T − H. In scaled X the conversion factor is K = 10⁶/(2 N r_s²) in µHa/e. H = K ∇log|L| · ∇log|R|. Their expectations agree by integration by parts on the periodic cell with the signed LR product. For the fluid R = L. The signed average (T + H)/2 at a given pair is −K/4 times

    Δ log|L| + Δ log|R| + |∇log|L| − ∇log|R||².

Thus at fixed separation a derivative of the logarithm and a squared gradient can have large cancelling fluctuations. In the short C11 job ΔT = −27.33 and ΔB = −52.10 imply ΔH = +24.77. The mean kinetic can look flat. Likewise V cancelled much of T in the short energy trace.

* Primary C11 warning checks are early minus late T, V and B and uniform minus ordered first-star power. Include H, (T + H)/2, E − B, T + V, the paired raw and price gains and the separate start groups. Recompute the ratios after each deletion. Include C10 and the between-twist contrast. Report differences from the short estimates with independent errors. A smaller z alone cannot establish equivalence. Check whether the old magnitude is excluded at three fresh errors and whether the new diagnostic itself differs from zero at three errors. Report partial resolution. Keep incidental flags visible.
* Within each full job take four consecutive windows of 1024. Compare the original signed contrasts to their new values and their uncertainties at the same length. These windows share chains. Keep them descriptive. Use common 512-step block sensitivity for the main contrasts. Check split R-hat on signed influences and show the direction of drift in both start groups. No selecting a start or a time window to change the energy.
* Reconstruct both endpoint signs, the guide denominator, the local energies and B. In each half of each new C11 job and the original short one inspect the point of largest absolute B influence. Also test any production flag for a single draw over 10% squared influence. Check signed stencils at each endpoint, including the actual last layer, and independently reconstruct the gradient dot product. A per-endpoint kinetic or balance error over .03 µHa/e at spacing .001 calls for a finer step and explicit disclosure. Keep all observations.

Archive compact cards and checksums per batch on the research branch. Raw trajectories and binaries remain in the private exports. Do not move the launch checkout between batches.
