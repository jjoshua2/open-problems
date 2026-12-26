# X-heg-guide31 protocol, 2026-12-26 03:29 UTC

Frozen comparison, fully polarized triangular 128, rs 31, D models from 8802d3624. No parameter selection on new measurements. Generate two independent repeats (3,4), each 12 chains and 8192 retained draws per chain per final twist (10 and 11) per phase. Aim for a third (5) if the measured wall cost permits completion, independent of outcomes. Use full repeats only for the headline gap. Keep partial jobs and failed attempts. Use the c=3N kinetic guide for the fluid. Independently sample pinned crystal configurations with jittered HMC and project signed translations using the bounded joint proposal. Keep the conventional projection on the same draws as a check. Include a secondary test of the frozen Smooth density changes on both partners.

Negative gaps favor fluid. Equal weights per twist and repeat. Use independent chain jackknife errors for ratios, inspect lag, block sizes through at least 1024 draws, start and time splits, and kinetic residuals. Do not declare a sign unless the new batch signs agree, both pooled twist signs agree, both chain and block tests exceed three SE and diagnostics support the inference. Show disagreement with previous estimates. Keep old direct and guided results separate. The old 128/31 guided comparison reused crystal data. These are finite variational contrasts.

Other exploratory steps can use the earlier banks to develop density regularization. Name training, selection and holdout sets before applying to fresh samples. Do not fold the fresh confirmation into a force solve.

### Stopping and transfer rules, before any fresh measurements returned

After batches 3 and 4, launch 5 only if the time to 06:27 UTC minus 15 minutes exceeds 1.10 times the average cost of the first two batches. This leaves time for analysis. If 5 cannot fit, spend the balance on controls and amplitude tests. No adaptive signs or errors in this rule.

Freeze a density-transfer candidate before the tests. Let S(r) be the existing Smooth Fourier coefficients, normalized by dividing by sqrt(r). At 31 use weights (4,2,1)/7 on 30,32,33 for a leave-31-out prediction. Compare the linear least-squares smoother (4,3,2,1)/10 on 30 through 33. Restore sqrt(31), keep all D31 non-Fourier parameters. Both rules leave a linear dependence of S on r exact. Primary amplitude comparison is the smoother against Smooth. The leave-out vector tests transfer of just the Fourier part. All rules use the same coefficient weights for both phases. Test on old U,V and on fresh batches 3 and 4 with signed integration by parts. The paired estimates can guide independent direct tests.

### Secondary panel, 03:40 UTC

If time allows after the required comparisons, test the same rule at the other seven size-density combinations on historical U and V. At each target regress the four Smooth vectors divided by sqrt(r) using equal weights and a straight line in r. Compare with omitting that row and evaluate both at the target. The endpoint leave-out weights include extrapolation. This secondary panel is retrospective. The new 128/31 batches remain separate.

### Exploratory projected force, 04:07 UTC

After seeing the first guide energies (gas 10,11 and crystal 10), before any fresh amplitude changes or second repeat, test a density-only step using the historical signed projection directly. Keep the 128/31 D states. Estimate a damped gradient metric from T on a fixed evenly spaced subset, separate from W,X,Y which provide three signed forces evaluated on all draws. Form a quadratic shrinkage estimate by excluding the diagonal force products. Use a .05 relative diagonal ridge, cap the resulting step between zero and one and limit the RMS change of the log amplitude to .15 on the metric subset. Use the same rule in both phases. Test on archived Z and then on guided batches. Compare to Smooth, Pool and D, with unshrunk updates as controls. Batch 4 is untouched at registration. This is a secondary test using more training data than Smooth. Do it after the planned comparisons if CPU time permits.
