# What transferred from retaining one direction?

[Reservation](../../claims/X-retained-direction-large.md) · [Final log](../../log/2026-12-29-X-retained-direction-large-Codex.md) · [Reproduction and checkpoints](https://github.com/jjoshua2/open-problems/tree/645d369c94a317e85774b6e973e240697d4b416e/research/retained-direction-large) · [Screen numbers](screen.json)

**Keep one previous direction if the number of updates is small. Refit the global quadratic first on these two magnets.** At the selected half step, recycling reduced pyrochlore energy by another 44 ± 3 millionths per site after two projected updates. That advantage fell to 3.0 ± 0.3 after six. On shuriken the same figures were 1.70 ± 0.36 and 0.16 ± 0.04. Those are small against the total change. These are iterations in one fixed, small, sampled space. Most of the CPU time goes to building and checking that space, so the iteration count alone does not measure a wall-clock speedup.

## Matched spin screens

Each number is a per-site change times one million. Negative values favor the candidate. The comparison uses the same configurations for both states. The two independent seeds have equal weight. Errors are based on deleting entire chains, then combining seed errors in quadrature. The estimates condition on the fit. Multiple related controls share data.

| Fit and comparison | Pyrochlore 64 | Shuriken 96 |
|---|---:|---:|
| Refit one global quadratic, half step vs parent | −220.7 ± 7.9 | −24.1 ± 2.3 |
| Fit only differences between bond classes, half step vs parent | −131.7 ± 5.8 | −0.4 ± 0.9 |
| Joint quarter step vs parent | −173.8 ± 3.9 | −17.9 ± 1.2 |
| Joint half step vs parent, selected | **−276.7 ± 8.8** | **−27.6 ± 2.5** |
| Joint full step vs parent | −269.3 ± 21.7 | −21.9 ± 5.2 |
| Retain minus reset, joint half step after two iterations | −44.0 ± 2.7 | −1.70 ± 0.36 |
| Retain minus reset, joint half step after six iterations | −2.98 ± 0.31 | −0.16 ± 0.04 |

These effects overlap. For example, a bond-only fit changed shuriken very little, even though the joint fit beat the global one by a few millionths in this sample. The joint gain comes mostly from retuning the parent. Bond dependence has a much larger independent effect on pyrochlore. Neither result establishes a broken lattice symmetry of the exact ground state.

### What variance tells us

On the same draws, estimated total energy variance went from **0.201 ± 0.003 to 0.258 ± 0.006** on pyrochlore and from **0.149 ± 0.004 to 0.174 ± 0.005** on shuriken. In both cells the energy fell. The full updates had still larger estimated variances, 0.460 ± 0.013 and 0.222 ± 0.007. The half step retained comparable or better energy and reduced variance relative to a full step. Optimizing variance alone would have rejected a useful energy decrease.

For these sizes we compute the Hamiltonian action by summing over all connected configurations at each sampled point. This gives a sampled residual norm. It lacks the deterministic contraction available in the [SOC 19 experiment](../impurity-variance-step/README.md). The squared residual in the small projected space can miss errors outside that space. Monitor the full action on held-out draws and select by energy with a variance and tail check.

### How the test was run

The spin space includes the existing signed quadratic state, its underlying projected determinant, 12 partial sums of spin exchanges on that determinant, and the centered quadratic term. Ties in the rank of the absolute pair orbital on a bond are kept together. Both lattices gave 16 bonds per class. We whitened the sampled overlap after removing the parent component, dropped near-null modes at 0.002 of the top eigenvalue, symmetrized the projected Hamiltonian and used Hermiticity for the parent cross terms. Both optimizers used six identical small Ritz solves except that one retained a projected previous vector. A near-convergence orthogonality assertion in development led to QR on each step, followed by rebuilding both fits. The half step is the amplitude average of the parent and the training-normalized fitted vector.

| Attempt | Seeds and budget per seed | Result and decision |
|---|---|---|
| Parent fit and tests | Both cells, 14901 fit, 14902 and 14903 tests. 32 × 512, 128 burn | Full step on parent draws was unstable. Pyrochlore paired effects −103 ± 207 and −378 ± 77, shuriken +27 ± 27 and −27 ± 31. |
| Direct full trial | Pyrochlore 15011/12, 32 × 1536. Shuriken 15013/14, 32 × 768. 192 burn | Energies −0.498108 and −0.498069, −0.440131 and −0.440122. Hill estimates at √n were 1.59–1.94. Nominal errors are unreliable. |
| First positive guide | Pyrochlore 15211/12, 32 × 2048. Shuriken 15213/14, 32 × 1024. 256 burn | Full-step effects −241 ± 42 and −280 ± 53, −36 ± 14 and +3 ± 27. Large tails persisted. Reset actually led by about 9 on pyrochlore at full scale. Used 15211 in choosing half scale. |
| New half-step guide | Pyrochlore 15301/02 and shuriken 15303/04. 32 × 2048 each, 256 burn | Pyrochlore −268 ± 15 and −286 ± 10. Shuriken −24 ± 3 and −31 ± 4. Marginal means −0.4981562 ± 0.0000195 and −0.4401268 ± 0.0000106. Selected for direct checking. |
| Implementation tests | 16 regularly spaced plus 8 extreme configurations per seed and all connected rows | 5,542 and 5,914 amplitudes. Largest fresh C vs JAX local-energy disagreement 1.4e−8/site on either cell, zero phase mismatches in verifier checks. See the failure below. |

All custom spin runs used FP64, 200 initial guide sweeps, a 5% direct proposal mixture and thinning by two. Half the starting rows were taken from the host archive and half generated separately. The first bridge used density proportional to the host squared times F² + 0.02(1 + R), with F the candidate factor and R the sum of squared off-diagonal host energy contributions. The second used the half-step factor and added 0.002 V² for the centered quadratic feature V. The energy is the sum of the scaled amplitude times its scaled Hamiltonian image divided by the sum of squared scaled amplitudes. No trimming. Half-step weight ESS fractions exceeded 0.85. The square-root Hill estimates for the energy influence exceeded 2.69. The new guide and the step changed together, so this does not isolate their individual effects on tails.

**Numerical limitation.** Shuriken seed 15304, row 23821 had an absolute local-energy mismatch of 5.35e−7/site against a 1e−7 threshold. Its importance weight was 4.97e−8. The original direct C vs JAX check missed too. An intermediate earlier interpolation threshold was still marginal at 1.04e−7. The final C and JAX evaluators recover signed amplitudes along opposite rank-one displacements once R exceeds 1000 and use larger offsets. They passed on the same rows with identical coefficients. The old pivoted trace still misses on this row and remains a screen. The direct verifier uses fresh amplitudes. See [all attempts and parity tests](https://github.com/jjoshua2/open-problems/tree/645d369c94a317e85774b6e973e240697d4b416e/research/retained-direction-large).

## Periodic Hubbard 8×8, 28 up and 28 down

The parents are [#419](https://github.com/quantum-many-body-leaderboard/open-problems/pull/419) at U = 8 and [#420](https://github.com/quantum-many-body-leaderboard/open-problems/pull/420) at U = 4. Their quoted SEs are 82 and 50 millionths/site and both have limited warm-up evidence. All effects below use the same millionths/site units as above.

| Attempt | U = 8 | U = 4 |
|---|---:|---:|
| Retune 13 existing channel scales, full retained step, held-out | +70.7 ± 87.3 | +32.1 ± 18.3 |
| Ten new diagonal features, full retained step | +0.7 ± 9.1 | −4.1 ± 2.5 |
| Ten features, half retained step | −5.2 ± 4.5 | −3.9 ± 1.3 |
| Ten features, half reset step | −6.8 ± 2.8 | −3.7 ± 1.2 |
| One local empty-site feature, half step | **−3.64 ± 0.93** | +0.63 ± 0.33 |

The single feature counts empty sites with no adjacent doubly occupied site. At U = 8, multiplying the parent by 0.98790165 + 0.00171753 times that count helped by −3.86 ± 1.21 and −3.41 ± 1.40. At U = 4 the same form with its own fitted coefficients pointed the other way. The U = 4 half-step ten-feature estimate narrowly cleared three nominal SE before rounding and multiple comparisons. Its two changes were −4.21 ± 1.77 and −3.52 ± 1.77. The reset control nearly matched it. Keep these as possible small improvements. A straightforward independent energy comparison at the current precision cannot resolve them.

The parent tests used seed 15891 on 8 × 8 draws with 12 burn sweeps for each U, plus a U = 8 implementation pilot at 15890. Both states matched the original amplitude fixtures. The first channel fit used 15901 with 16 × 96 and 96 burn sweeps. Its sole holdout 15902 used 16 × 96 and 128 burn sweeps. Both samples then informed the exploratory search for diagonal correlations. A new ten-term fit and one-variable control used both seeds for training. Tests used fresh seeds 15911 and 15912, 24 × 128 each after 160 burn sweeps. All custom runs used double precision and two sweeps between measurements. The largest reported log drift on those fresh chains was 4.43e−6 at U = 4. No chain rebuild failed.

For a trial (1 + d)ψ, Hermiticity makes the two linear terms in the energy numerator equal in expectation. We used twice the parent local energy times d and kept the exact connected action for the quadratic term. The direct noisier ratios are in [the summary](screen.json). They give −1.88 ± 7.19 for the single U = 8 half step and −5.32 ± 6.53 for the U = 4 ten-term half step. A separate signed sum over all hops on the exported filters agreed with the projected local energies within 3e−11/site on 16 rows per state. The projected estimates condition on parent support. Check with a fresh direct sampler before treating a small difference as a record.

The [archive](https://github.com/jjoshua2/open-problems/tree/645d369c94a317e85774b6e973e240697d4b416e/research/retained-direction-large) includes per-seed draw counts and settings in the reports, fit coefficients, the full six-step trajectories, chain summaries, source blob IDs, candidate files, digests and build and replay commands. Raw configurations are regenerated by the scripts. Approximate CPU time for the custom sampling was 1.63 core-hours, excluding builds and the separate verifier.

## Independent production and reliability

The initial 2.7.1 plans use 26ecd95d430f5f2b24f21cb1c4c84410a74cd510. The index advanced to 2.7.2 and 2.8.0 while these pairs were in flight. Each individual pair stayed on its original verifier. Each plan uses random starts, the archived FP64 C evaluator, 4096 corrected guided burn sweeps and 16 ordinary sweeps. The initial plans use ordinary exchange production with compact evaluation, 256 ladders of 16 replicas for parallel tempering and 1024 chains for plain sampling. All energies below use the QMBL per-site convention. Every reported SE on a warning card is nominal. The screen estimates never enter the combined score.

### Pyrochlore 64

[Plan](pyro64/plan.json) · [PT](pyro64/first.json) · [Plain](pyro64/second.json) · [Summary](pyro64/summary.json) · [Entry-format research output](pyro64/entry.json) · [Frozen state](https://github.com/jjoshua2/open-problems/tree/645d369c94a317e85774b6e973e240697d4b416e/research/retained-direction-large/candidate64)

| Seed | Draws | Energy/site | SE, chains / blocks / autocorrelation, millionths per site | Peak split R-hat | Largest share of variance | Wall seconds |
|---|---:|---:|---:|---:|---:|---:|
| PT 181215301 | 65,536 | −0.49809326 | 31.60 / 31.37 / 31.05 | 1.0126 | 6.93% | 5843.7 |
| Plain 181215302 | 65,536 | −0.49815541 | 32.45 / 30.79 / 29.43 | 1.0225 | 3.06% | 1666.8 |

**Passed with warnings.** The research pair is −0.49812351/site with nominal SE 0.00002264. PT flagged an unreliable SE (tail index displayed as 2.00). Plain flagged tails and modes. Both flagged R-hat. Agreement was 1.37 nominal combined SE. No early abort, nonfinite field or skipped kernel check. The runner exited zero and the independent card audit returned no problems. Do not use the nominal sigma margin alone for ranking.

Both full measurements are below [#632](https://github.com/quantum-many-body-leaderboard/open-problems/pull/632) at −0.49784599, the [previous guided parent](../../log/2026-12-28-X-spin-burn-verified-Codex.md) at −0.49782769 and the published target −0.49240. Against the queued estimate the combined change is −277.52 millionths per site. The most extreme PT draw is +0.01592/site, which moves the average upward. Its displacement from the mean divided by 65,535 is about 7.84 millionths/site. The analogous plain draw is about −0.66325/site, with a 2.52 millionths/site effect. The first and second halves differed by 0.34 and 0.46 nominal SE within the respective samplers. Both chain and blocking diagnostics are retained. No point was removed.

On the separate paired screen 63 of 64 individual chains favored the half step. Dropping any one whole chain from its own seed left the gain between 263 and 290 millionths per site. Both time halves in both seeds gave the same sign. See [all paired chain changes](influence.json) and [the calculation](influence.py), run next to the archived assessment script and regenerated traces. Run the [order check](order_check.py) from the archived experiment directory after building both host libraries. Together with the unadjusted production scores, this supports a new internal best with a tail caveat. It does not establish an official measurement.

### Shuriken 96

[Original plan](shuri96/plan.json) · [First score](shuri96/first.json) · [Timeout verdict](shuri96/summary.json) · [Frozen state](https://github.com/jjoshua2/open-problems/tree/645d369c94a317e85774b6e973e240697d4b416e/research/retained-direction-large/candidate96)

[The queued parent #633](https://github.com/quantum-many-body-leaderboard/open-problems/pull/633) reports −0.44009446 ± 0.00001129/site. The previous guided pair for the same parent reports −0.44007763 ± 0.00001151. The reference is −0.438260 ± 0.000012. On the exploratory half-step bridge, 59/64 chain means favored the new state. The two halves of each seed agreed in sign. All single-chain omissions gave improvements between 22.8 and 32.0 millionths/site. These are paired screen results only.

The 2.7.1 ordinary PT score reached 36,864 of 65,536 draws at 15,202.5 seconds. The partial mean was −0.44009851/site with nominal SE 0.00002357 and warnings for heavy tails and spikes. It lacks a full first score and the second was skipped. The gate is checked at a block boundary. This explains the overrun beyond the four-hour limit. The first 4096 guided sweeps took 104.0 minutes, and the following 16 ordinary sweeps brought that to 131.2 minutes. The archived partial estimate has no standing in ranking.

**Preplanned change for a time limit.** See the [conditional plan](https://github.com/jjoshua2/open-problems/commit/66e5b8f960c95546418a023d5cf66ce97edc2e50). The second attempt uses [the same state and seeds](hybrid96/plan.json) in a new directory, under 2.9.1 at 0cc96966e85493fce7f28d19c43e365bd15eec0d. The PT production method changes to the hybrid physical refresh protocol. It also enables C host duplicate elimination and passive traces. [The C host check](order_check.py) gave identical values after permutation, different chunk sizes and restoring repeated rows in [both cells](order_check.json). This equality check measures no speedup. See [the command](hybrid96.sh), run from the archived experiment directory. The later 2.9.1 pin with automatic lattice checkpoints was released during this attempt. Neither of these runs uses that later code. The two attempts share seeds. Never combine them as separate measurements.

**The hybrid first sampler also exhausted its time budget.** [Scorecard](hybrid96/first.json) · [Verdict](hybrid96/summary.json) · [Diagnostics](hybrid96/first.diagnostics.json) · [Trace](hybrid96/first.diagnostics.json.trace.npz). The final sample count was again 36,864 of 65,536. Its partial mean was −0.44012362/site with nominal SE 0.00002483. Neither attempt produced a qualified first score or started the second sampler. Neither partial window is a ranking estimate. Both report `failed_stage=first` and `stop=time_cap`. The lattice runner has no separate `partial_energy_rows` field.

| PT attempt, seed 181215303 | Guided burn (min) | Total burn (min) | Production through stop (min, approx.) | Total (s) | Peak split R-hat | Bulk ESS | Largest variance share |
|---|---:|---:|---:|---:|---:|---:|---:|
| Ordinary, 2.7.1 | 104.0 | 131.2 | 122.2 | 15,202.5 | 1.0075 | 35,026 | 3.78% |
| Hybrid, 2.9.1 | 213.1 | 227.6 | 13.7 | 14,477.1 | 1.0011 | 37,763 | 6.69% |

The ordinary card flags unreliable sigma (Hill 1.99). The hybrid card warns about tails (Hill 2.14), spikes and a large draw. It also recorded a burn-time projection over the cap, before burn actually completed. The C host evaluated 4,687,082 of 7,151,616 requested energy rows, saving 34.46%. The hybrid trajectory used 144 PT sweeps, 576 extra physical refresh sweeps with 102,441 changes, 745,523 of 3,538,944 physical exchange proposals accepted, and 81,058 of 294,912 PT swap proposals accepted. All 36,864 checked draws agreed. The independent trace reader matched the scorecard and digest. No custom starts, trimming or score-driven stops.

The large difference in burn times even for the same inputs shows why these wall times cannot isolate algorithmic speedup. At the observed hybrid production rate, 65,536 draws would have taken about 24.4 minutes after burn, or **about 252 minutes total** under the observed load. That projection has no safety allowance and covers only the first sampler. If revisiting this candidate, time the integrated guide on an uncontended machine, include both ordinary burn and production, budget separately for the second sampler, and use a fresh checkpoint-enabled pair with extra margin. These completed time-limit verdicts cannot be resumed. Preserve the full trace and inspect tails before ranking.
