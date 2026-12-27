# Disjoint sampler comparison at 31

**Next measurement, currently unscored.** The [new 64-electron repeat](kinetic-results.md) failed to match the original guide within two errors, and both earlier Mobile tests share the same reference. [tailpair.py](tailpair.py) samples both sides from scratch at final twists 10 and 11. It accepts exactly three frozen polarized fluids, Refit at 64 and 128, and Flex at 128. No old paths or guides are used. The preselected primary check is the physical probability of $q>30N$ for $q=|\nabla_X\log|\psi||^2$. Compare the [Mobile](mobile.md) estimate to the [guide](refitguide.md) after self-normalized reweighting. Include both twists separately.

Run in a clean export after [the build](replay.md#build-once-in-that-scratch-directory). These commands are sequential.

~~~bash
source motion/env.sh
research_cpu motion/tailpair.py refit64
research_cpu motion/tailpair.py refit128
research_cpu motion/tailpair.py flex128
~~~

Each command uses four independent repetitions of 12 chains at each twist for each arm. Burn 4096 moves, then retain 4096 per chain, 393,216 positions per arm per model. Compare with the earlier burn of 1376. Steps, masses and extra symmetric proposals match the two earlier protocols. Mobile's Gaussian standard deviation is $.04\sqrt{64/N}$, the guide's $.063\sqrt{128/N}$. Decode the seeds as $58000000+10000k+100i+10t+a$, where k is the zero-based model index in command order, i the repetition index, t the twist index and a the arm (direct 0, guide 1). Each job uses an independent stream. Countercheck that path digests never repeat. The signed crystal comparison is a separate experiment.

Report the equal-twist difference in physical tail mass, its start and time contrasts and maximum block error. Outside two chain errors warrants a warning, even if another cell agrees. Compare energy estimators in µHa/e, carrying the shared-chain covariance through the smooth split at the same gradient scale. Keep the guided and partitioned kinetic residuals. Direct B has divergent variance near simple nodes. Few observed entries can also invalidate the empirical error on a bounded indicator. No stopping or selecting models based on favorable energies.

**Cost estimate.** Four low-priority CPU threads and BLAS one. Based on the original shorter-burn runs, allow about an hour at 64 and 2–4 hours per 128 model. Allow 1–2 GiB scratch per model for the banks and 2 GiB resident as a planning estimate. Each job writes a separate bank, and completed matching banks are reused on restart. Add the flag `--cached` to disallow new draws.

**Implementation test.** Append `--smoke` to use one repetition with 128 burn and only 64 retained per chain, using a different seed range starting at 59000000. No result from this mode supports a physical claim. It tests both direct and guided sampling, chain disjointness, core and tail recombination, local-energy replay, and cached reuse. A zero hard-tail count provides no useful uncertainty estimate.

Both fresh sampling and cached replay passed on [Refit 64](data/tailpair_refit64_smoke.json), [Refit 128](data/tailpair_refit128_smoke.json) and [Flex 128](data/tailpair_flex128_smoke.json) at both twists. The 12 short jobs recorded a maximum replay discrepancy below $4\times10^{-12}$ µHa/e for energy, kinetic energy and kinetic residual. Their sampler and measurement times summed to 142 seconds. Peak RSS was 92,972 KiB. These small checks are excluded from all quoted physical estimates.

~~~bash
source motion/env.sh
for model in refit64 flex128 refit128; do
    research_cpu motion/tailpair.py "$model" --smoke
    research_cpu motion/tailpair.py "$model" --smoke --cached
done
~~~
