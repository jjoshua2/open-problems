# Longer sampling at 128 and radius 33

**The large kinetic excursion did not persist.** The energy ordering is still open. At equal weight on final twists 10 and 11 the fluid was higher by .238 ± .160 µHa/e, with maximum block error .174. Uniform and ordered starts gave gaps of opposite sign.

[Plan](plan.md) · [All trials and warnings](tables.md) · [Compact results](long.json) · [Commands](replay.md) · [Previous independent study](../matched33/README.md)

Eight chains per job, alternating uniform and ordered starts. Both length and proposal changed. Compared to the previous three matched batches, burn and production each doubled to 8192 cycles and the reversible trajectory used eleven instead of seven steps, step scales .068 in G and .078 in C. An independent plain proposal followed each trajectory. No change to target, phase-specific shared coefficients, guide or translation estimator. All results use 524288 fresh observations across two batches. No pooling with earlier jobs.

| Trial | Direct energy | Raw saving vs Local | Saving by gradient price | Mean balance |
|---|---:|---:|---:|---:|
| Fluid G | −29220.948 ± .118 | +.0459 ± .0132 | +.0287 ± .0033 | −1.49 ± 3.26 |
| Crystal C | −29221.186 ± .107 | +.0016 ± .0187 | +.0193 ± .0031 | −.84 ± 3.31 |
| G minus C | +.238 ± .160 | +.0443 ± .0229 | +.0094 ± .0045 | −.65 ± 4.65 |

The paired price savings again exceed .01 and three chain and maximum block errors. For single-chain deletions they range from .0270 to .0301 and .0179 to .0204. The price-minus-raw differences are −.0172 ± .0133 and +.0177 ± .0190. The direct gap at twist 10 is +.045 ± .192 and at 11 is +.430 ± .255. First-star power is .012145 ± .000027 for G and .079889 ± .000136 for C. Keep both phases. This is a finite polarized cell. It does not establish an intermediate phase.

## Drift checks

| Diagnostic | Prior flag | New estimate | New 512-cycle SE |
|---|---:|---:|---:|
| C11 uniform E, early minus late | −1.510 ± .472 | −.087 ± .544 | .447 |
| C11 B, early minus late | −52.10 ± 14.73 in the original short test | −7.55 ± 8.23 | 8.83 |
| C11 Bragg, uniform minus ordered | −.002955 ± .000587 in the original short test | −.000369 ± .000456 | .000391 |
| G10 B, previous third batch | +20.20 ± 4.77 | −2.49 ± 5.04 | 3.79 |
| G11 B time, previous third batch | −18.12 ± 5.92 | +2.47 ± 8.49 | 7.93 |
| C11 ordered price gain time | −.0343 ± .0101 | −.0104 ± .0149 | .0118 |

B is the signed kinetic balance in µHa/e. The previously flagged short C11 B and Bragg shifts lie well outside the new three-error intervals. The mean C11 balance is −5.50 ± 4.60. The smaller residual warnings did not recur at the three-error criterion. Some of the old values remain compatible with the new uncertainties.

All four earlier uniform-start time contrasts had the same sign. Their equal mean was −.832 ± .232, versus +.187 ± .292 for ordered starts. The fresh uniform and ordered contrasts were −.188 ± .263 and +.005 ± .285. Their difference was −.193 ± .388. The [common contrast](verify_long.py) combines independent jobs, pairing both halves of each chain. Keep the separate [batch and start numbers](long.json).

**A different concern remains.** With uniform starts the G minus C gap was +.642 ± .229, and with ordered starts −.166 ± .193. The contrast is +.809 ± .299, with block SE .342. Every deletion keeps its sign. G11 alone gave an E start flag of +1.211 ± .205 in batch 1, with 512-block SE .546, and −.328 ± .584 in batch 2. This is an example of the instability of small-chain errors. The difference between starts is large enough relative to the target energy to keep the absolute ordering open. Test this prospective contrast on future independent fits with both starts and new motion seeds. Conditioning on one start alone would change the comparison.

## What went wrong and what was recovered

* The first [short control](failed-control.json) reproduced a real failure of the ratio calculation. All 256 endpoint signs agreed. A uniform chain still had mean Bragg power .01477 just after cycle 128, below the other chains. Uniform sign .128 and three nonpositive leave-one normalizations preclude an energy. The [same-seed extension](first/directC11test.json) agreed on five initial checkpoints. That chain reached .127 at cycle 256 and averaged .075 after burn 2048. All extended control masses were positive. We kept the original failure, the new R-hat warnings and the exclusion of all controls. Short initialization can matter. This does not identify the cause of the historical 4096-burn fluctuation.
* The original per-endpoint audit applied one sign to the fluid. The weight uses the same endpoint twice. The [corrected check](signed.py) multiplies first and last signs even when the array has one point. The [odd permutation fixture](remaining.py) gave signs −1 and +1, rejected and passed by the old check. Both passed the corrected one and a deliberate negative weight failed both times. This error stopped G11 before its bank was saved. No estimate was kept. Replay used the same seed, sampler and evaluator. The [interruption](interruption.txt) and [completed C11 files](first.sha256) are archived. Production results of the previous matched study were unaffected. Its endpoint calls were all crystal calls.
* Batch 2 G11 chain 3 cycle 7376 (zero based) gave a .03541 µHa/e signed trace discrepancy at .001 against the .03 criterion. At .0005 the residual was .01536. Its estimated distance to a node was .000539 in scaled coordinates. Normal displacement by −1.2 times that distance flips the amplitude sign. The independent [rotated gradient divergence](finer.json) gave errors below .00030 at .00025 and below .000021 for Shared and .000041 for Local at .0000625. At .000125 the worst error was .00163, failing the separate .001 historical threshold. Direct value second differences became noisy as the spacing shrank. The normalized energy weight was 4.26e−9 in this job. No rows were omitted. Preserve the failed thresholds, even though the discrepancies have negligible weighted effect here.

The launch and recovery sequence consumed about 14.1 CPU core hours on 16,18,20,26 at nice 19 with peak process RSS 408464 KiB, no GPU. Retained production count 65536 per card, 57344 after deleting one chain. Each start has 32768 observations or 24576 after deletion. The split sensitivity uses 512-cycle blocks and signed numerator and denominator sums for every deletion. All widths from 8 through 2048 are on the direct cards.
