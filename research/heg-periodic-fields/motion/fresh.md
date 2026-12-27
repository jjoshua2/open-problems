# Independent reduction of the locked Flex repeat

Research only, polarized triangular 128 at $r_s=31$, final twists 10 and 11, fluid G minus translation-projected crystal C in µHa/e. A negative gap favors the fluid. [fresh.py](fresh.py) uses only the standard library and JSON under motion/data and day/data. It does no sampling or fitting.

From research/heg-periodic-fields, run with assertions enabled. The first command checks the old 2,048-draw A0–A2 archive. Run the second **after** [the entire reserved panel](replay.md#independent-flex-confirmation-to-run-next) and its combined gap file are complete.

~~~bash
nice -n 19 taskset -c 20 python3 -BS motion/fresh.py --smoke
nice -n 19 taskset -c 20 python3 -BS motion/fresh.py
~~~

Each writes JSON and Markdown exclusively under motion/data, named freshA0A2 or freshA3A8. Use --out with a different existing directory for a replay. The smoke check compares the separate A0A1 and A2 reports. Its combined row is descriptive, without an equal-half gate. No pilot observation contributes to the new gap. Keep the old day and motion metadata available even if the new banks live in a fresh export.

## What gets checked

The script requires the original Flex model bytes, joint training on X0–X2, 12 chains per job, and the prescribed seeds, counts and settings. It checks the recorded full-chain fingerprints and all direct and translation seeds for duplicate entries across X0–X5 and A0 through the last stage. This catches identical recorded paths. It cannot reconstruct the hashes from coordinates, detect partial reuse or prove independence.

For one job and one estimator let $a_i,b_i$ be the saved numerator and signed denominator for chain $i$. Compute $E=\sum a_i/\sum b_i$ and each deletion $E_{-i}$ by summing all other chains again. With $m$ chains, the jackknife variance is $(m-1)\sum_i(E_{-i}-\bar E_{-})^2/m$. The ordinary and bounded shifts reuse pinned coordinates. Subtract their separately normalized estimates **inside** each crystal deletion for the shift error. The fluid is identical for both laws. Never count the two proposals as replicates.

Average job estimates equally over twists and stages within each arm. Combine errors in quadrature with the same coefficients across independent jobs. Compare the resulting means and uncertainties with the [primary readout](readout.py) overall, by stage, by twist and by half when present. Rebuild even-minus-odd starts and Langevin .112 minus .143 step contrasts from the split chain sums. A5 and A8 use Langevin. A3, A4, A6 and A7 use HMC. Pooled subsets reuse jobs.

Only chain totals are available. Time splits, lag errors, autocorrelation factors, block SEs, acceptance rates, influence tails, signed weight ESS and maxima come from the job cards. Combine block errors at **each common width** before taking the maximum. Per-job ESS per second uses the archived autocorrelation estimate. Weight ESS is a separate fraction before serial dependence. Resource seconds sum elapsed job times including shifts. Readout costs are separate. Peak KiB is the largest process high-water mark.

## Decision and limitations

Both overall gap magnitudes must exceed three times both their chain and maximum block SEs. Require one common sign for both laws overall, at both twists, in A3–A5 and A6–A8, and for each sampler. An arithmetic miss is inconclusive. A missing panel or validation error stops the reduction. An arithmetic pass still requires diagnostic review. No automatic phase or improvement claim follows.

B and boundedB are integrated kinetic balance residuals, pinReg is a regularized pinned check. Examine the raw residuals even when the regularized check looks benign. The digest retains primary warnings and lists job lag cutoffs, three-chain-SE split and balance alarms, weight ESS below .25 or relative weight above 100, plus pooled balance and gap split warnings. The JSON includes the paired crystal shift and signed tails. For a positive shift the bounded gap moves down. A bounded proposal limits the unnormalized weight, while local energy can still have heavy tails. These checks cannot certify equilibration, absolute accuracy or a bulk phase.
