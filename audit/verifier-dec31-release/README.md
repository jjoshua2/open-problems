# December 31 verifier audit and frozen rechecks

The [research runtime](../../VERIFICATION.md) includes the [integration](https://github.com/jjoshua2/verifier/pull/58) and [final derivative and kernel checks](https://github.com/jjoshua2/verifier/pull/59).
[Gas sampling receipts](https://github.com/jjoshua2/verifier/pull/61) and [Gaussian evidence](https://github.com/jjoshua2/verifier/pull/62) are included at [bcf4ff03](https://github.com/jjoshua2/verifier/commit/bcf4ff03aa443d658e4a337144ad6b573a8effc7).
The upstream rehearsal stays at `83528b6f`. Existing runs keep their original verifier. No historical score, official record, entry branch or live sampler was changed.

## January 1, 10:46 a.m. Eastern

**46 of 69 frozen pairs passed.** All 31 lattice MPS pairs, plain #16 and 13 of the 14 mixed-gas records passed ordinary research checks. The remaining mixed-gas record #495 has no replay estimate. Of 23 flagged entries, #177 passed, #115 ran out of memory, #17, #149, #151 and #250 hit the time gate, #253 stopped on a runtime forecast, seven spin jobs were interrupted and nine original jobs remain running or queued. The one #17 recovery also timed out. [Results](results.csv) retain ten failed attempts, including the superseded #229 and #523 failures, plus seven interruptions. [Sampler diagnostics](samplers.csv) · [Checksums](cards.sha256) · [Frozen plan](pairs.csv).

### Flagged gas results

[**#177 passed with warnings**](jobs/53057245032/164293382564/177/entry.json). For 57 polarized electrons at rs 75 the ordinary pair gave −0.01347173270 ± 0.00000015421 Ha/e, a change of −0.21270 µHa/e from the frozen earlier estimate. The two samplers differed by 0.151 combined standard errors. Both warned on split R-hat and modes. The earlier estimate was flagged for short burn-in. No significance or ranking claim.

| Entry | First sampler | Missing evidence |
|---|---|---|
| [#115](jobs/53057245032/164293382766/115/summary.json), 57 polarized electrons at rs 40 | [Out of memory](jobs/53057245032/164293382766/115/first-error.txt) during local energy after 3,800 burn moves | No first card or public draw count |
| [#151](jobs/53057245032/164293382639/151/summary.json), 69 polarized electrons at rs 40 | [Time limit during burn](jobs/53057245032/164293382639/151/first.json) after 4,500 moves | Zero complete draws, no estimate |

Both summaries skipped the second sampler. Neither establishes a physics failure.

### Last three mixed-gas pairs

Each pair used 128 chains, 2,000 and 28,000 burn moves, 65,536 draws per sampler and 16 spin exchanges between saved steps. All six ordinary cards have clear crowded starts, settled spin order and 256 kinetic comparisons without kinetic advisories. Values below are per electron. The signed change is replay minus the matching frozen official value, with the two nominal errors combined in quadrature.

| Entry | Research energy ± SE (Ha/e) | Change ± SE (µHa/e) | Combined SE units | Log-amplitude R-hat warnings |
|---|---:|---:|---:|---|
| [#44](jobs/53056540980/164291091056/44/entry.json) | −0.00950175396 ± 0.00000031325 | +0.57259 ± 0.47192 | +1.213 | Second 1.01027 |
| [#65](jobs/53056540980/164291091046/65/entry.json) | −0.00852180817 ± 0.00000025240 | +0.10811 ± 0.36637 | +0.295 | First 1.01073, second 1.01380 |
| [#333](jobs/53056540980/164291091088/333/entry.json) | −0.05931474537 ± 0.00000249234 | −3.94537 ± 2.77492 | −1.422 | None |

Keep the earlier #328 and #454 unreliable errors and the #329 kinetic discrepancy. No result here changes an official label.

### Flagged #250 and #253 stopped on the first sampler

| Entry | Completed draws | Stop | Evidence |
|---|---:|---|---|
| [#250](jobs/53057245032/164293382475/250/first.json), polarized BCC 64 at rs 90 | 24,576 of 65,536 | Time limit during sampling, zero energy rows in the unfinished block | [No estimate](jobs/53057245032/164293382475/250/summary.json) |
| [#253](jobs/53057245032/164293382523/253/first.json), Hubbard square 144 | 8,192 of 131,072 | Sampling projected to need 10.6 more hours with 1.2 remaining | [Unqualified screen](jobs/53057245032/164293382523/253/summary.json) |

Both second samplers were skipped. The #253 local-energy cross-check passed. The screen warned on split R-hat, effective sample size, tails and modes. Its partial statistics remain on the public card only. Neither attempt supports a pair comparison or a physics rejection.

### Flagged #149 reached the time limit

[Job 164293382614](https://github.com/jjoshua2/verifier/actions/runs/53057245032/job/164293382614) used the ordinary evaluator because the available compiled kernels do not cover the BCC cell. The [first card](jobs/53057245032/164293382614/149/first.json) records 24,576 of 65,536 draws and 2,304 local energies in the unfinished block. The [summary](jobs/53057245032/164293382614/149/summary.json) reports only the time gate as failed. The second sampler was skipped. No new energy or comparison with the earlier estimate is available.

<a id="three-spin-interruptions"></a>

### Spin interruptions

| Entry | Original job | Artifact | Public plan | First seed |
|---|---|---|---|---:|
| #245 | [164293382483](https://github.com/jjoshua2/verifier/actions/runs/53057245032/job/164293382483) | [18397896387](https://github.com/jjoshua2/verifier/actions/runs/53057245032/artifacts/18397896387) | [plan](jobs/53057245032/164293382483/245/plan.json) · [startup](jobs/53057245032/164293382483/245/first-start.txt) | 20310245 |
| #325 | [164293382560](https://github.com/jjoshua2/verifier/actions/runs/53057245032/job/164293382560) | [18384051656](https://github.com/jjoshua2/verifier/actions/runs/53057245032/artifacts/18384051656) | [plan](jobs/53057245032/164293382560/325/plan.json) · [startup](jobs/53057245032/164293382560/325/first-start.txt) | 20310325 |
| #344 | [164293382533](https://github.com/jjoshua2/verifier/actions/runs/53057245032/job/164293382533) | [18383312509](https://github.com/jjoshua2/verifier/actions/runs/53057245032/artifacts/18383312509) | [plan](jobs/53057245032/164293382533/344/plan.json) · [startup](jobs/53057245032/164293382533/344/first-start.txt) | 20310344 |
| #414 | [164293382141](https://github.com/jjoshua2/verifier/actions/runs/53057245032/job/164293382141) | [18383556677](https://github.com/jjoshua2/verifier/actions/runs/53057245032/artifacts/18383556677) | [plan](jobs/53057245032/164293382141/414/plan.json) · [startup](jobs/53057245032/164293382141/414/first-start.txt) | 20310414 |
| #418 | [164293382527](https://github.com/jjoshua2/verifier/actions/runs/53057245032/job/164293382527) | [18409950519](https://github.com/jjoshua2/verifier/actions/runs/53057245032/artifacts/18409950519) | [plan](jobs/53057245032/164293382527/418/plan.json) · [startup](jobs/53057245032/164293382527/418/first-start.txt) | 20310418 |
| #429 | [164293382416](https://github.com/jjoshua2/verifier/actions/runs/53057245032/job/164293382416) | [18390759512](https://github.com/jjoshua2/verifier/actions/runs/53057245032/artifacts/18390759512) | [plan](jobs/53057245032/164293382416/429/plan.json) · [startup](jobs/53057245032/164293382416/429/first-start.txt) | 20310429 |
| #461 | [164293382657](https://github.com/jjoshua2/verifier/actions/runs/53057245032/job/164293382657) | [18396109128](https://github.com/jjoshua2/verifier/actions/runs/53057245032/artifacts/18396109128) | [plan](jobs/53057245032/164293382657/461/plan.json) · [startup](jobs/53057245032/164293382657/461/first-start.txt) | 20310461 |

All seven exceeded the 335-minute step deadline. The [artifact manifest](timeouts.csv) records the checked ZIP and extracted public file digests. Only the plans and three startup lines per job were usable. No completed burn interval was logged. The first scores, passive spin reports, production counts and advisories are missing. Blank counts mean unknown. Neither a pair estimate nor a physical failure follows. The original [score loop](https://github.com/jjoshua2/verifier/blob/50ee1029e4e97caefa72a4374622e18d5e417d93/qrec_verify/score.py#L860-L910) checks elapsed time between synchronous burn calls. The 2.65-hour limit cannot preempt the first 256-sweep call. The artifacts do not isolate initialization, compilation and execution time. No repeats.

### Seven more mixed-spin record checks

[Run 53056540980](https://github.com/jjoshua2/verifier/actions/runs/53056540980) used the ordinary packaged JAX evaluator on all 14 new scores. Each reached 65,536 draws on 128 chains after 2,000 and 28,000 burn moves respectively. Crowding and spin-order gates passed. No kinetic path advisory, burn cap or skipped kernel check was reported. Signed differences are replay minus frozen official estimate, in µHa/e.

| PR | rs | Difference | Combined SE | Difference / SE | Warnings |
|---|---:|---:|---:|---:|---|
| [454](jobs/53056540980/164291091121/454/entry.json) | 5 | −3.763 | withheld | withheld | Both tails, second uncertainty unreliable and kinetic estimators |
| [331](jobs/53056540980/164291091072/331/entry.json) | 7 | −6.993 | 3.611 | −1.937 | Both tails |
| [332](jobs/53056540980/164291090980/332/entry.json) | 8 | −1.951 | 3.075 | −0.635 | Both tails and first kinetic estimators |
| [456](jobs/53056540980/164291091002/456/entry.json) | 10 | +0.655 | 2.884 | +0.227 | Both tails |
| [52](jobs/53056540980/164291091003/52/entry.json) | 30 | −1.698 | 1.861 | −0.912 | None |
| [50](jobs/53056540980/164291091172/50/entry.json) | 60 | +0.407 | 0.638 | +0.638 | First R-hat 1.0117 |
| [49](jobs/53056540980/164291091116/49/entry.json) | 70 | −0.120 | 0.554 | −0.216 | Second R-hat 1.0107 |

On [#454 seed 20300454](jobs/53056540980/164291091121/454/second.json), one draw accounted for 7.59% and one chain for 8.10% of the variance. Keep the nominal error in the ledger and withhold significance. The kinetic-estimator warning here and on #332 concerns two sample means. The independent pointwise derivative comparisons had no advisory. No pair changed an official label.

### Mixed #495 timed out

[Job 164291090836](https://github.com/jjoshua2/verifier/actions/runs/53056540980/job/164291090836) used the ordinary evaluator because the runner lacked AVX-512 as seen by the verifier. The host model alone does not establish that the instructions are available. The [first card](jobs/53056540980/164291090836/495/first.json) records 9,650 burn moves, 128 chains, thinning 226 and four workers. Burn took 8,862.9 seconds. The time gate fired at 15,842.72 seconds during local energy, with 512 rows in an unfinished block and zero completed draws. The [summary](jobs/53056540980/164291090836/495/summary.json) skipped seed 20300495. The missing final checks and diagnostics cannot establish a physics verdict. No comparison with the frozen −0.0226265 ± 0.00000023 Ha/e. [Control measurements](../../log/2026-12-31-X-verifier-495-runtime-Codex.md) support [one CPU-gated recovery](https://github.com/jjoshua2/verifier/actions/runs/53086560365). All four hosts failed the AVX-512 preflight. No measurement started. The recovery is closed as unresolved.

### Flagged #17 timed out

The [original first score](jobs/53057245032/164293382636/17/first.json) at 50ee1029 ran 2,500 burn moves in 249.3 seconds, then reached the 2.65-hour deadline during local energy. It retained counts of 49,152 finished draws plus 3,840 local energies in the next block. The [summary](jobs/53057245032/164293382636/17/summary.json) skipped the second seed. The missing closing diagnostics reflect the incomplete measurement. There is no comparison against the earlier −0.02445297 Ha/e. See the [runtime check](../../claims/X-verifier-17-runtime.md).

[Timing and split recovery](../../log/2026-12-31-X-verifier-17-runtime-Codex.md) · [one bounded workflow](https://github.com/jjoshua2/verifier/actions/runs/53085787124). On January 1 the [first card](handoff-17/first.json) qualified with a split R-hat warning of 1.0139. The [plan](handoff-17/plan.json) and first card match the first job log and [artifact](https://github.com/jjoshua2/verifier/actions/runs/53085787124/artifacts/18391301002). After three CPU mismatches, [host four](https://github.com/jjoshua2/verifier/actions/runs/53085787124/job/164472304295) hit the 5.25-hour time gate during [second-sampler local energy](jobs/53085787124/164472304295/17/second.json). The [summary](jobs/53085787124/164472304295/17/summary.json) confirms no pair passed. The 3,680 partial rows are separate from 61,440 complete draws. [check_17.py](check_17.py) matched both handoff files to the final job. The recovery is closed unresolved. Neither a host preflight nor a handoff counts as an extra attempt.

### Lattice results

**All 31 lattice MPS checkpoints matched at the indexed precision.** The original [hosted jobs](https://github.com/jjoshua2/verifier/actions/runs/53055132951) returned 29 accepted pairs and one incomplete attempt. The separate #229 and #523 recoveries both succeeded. The two unsuccessful attempts have their own rows and contribute no pair estimate. Every accepted pair retained 512 sampling checks per seed. The largest absolute discrepancy was 4.95 × 10⁻¹¹ per site (#524). The maximum absolute raw versus QR log squared-norm difference was 5.89 × 10⁻¹⁴ (#163). The largest absolute sampling z was 2.114 (#164), below 4.0. Seventeen accepted pairs omitted optional variance due to memory. Their deterministic energy checks do not establish zero physical variance.

**[Recovery of #523](../../log/2026-12-31-X-mpo-523-sampling-recovery-Codex.md).** The [first attempt](jobs/53055132951/164286548746/523/summary.json) skipped sampling at an estimated 8.98 GB. The [only retry](jobs/53061658974/164307875252/523/entry.json) kept both seeds and all draws, used 4,096-row batches and estimated 7.626 GB under the same 8 GB cap. The [job](https://github.com/jjoshua2/verifier/actions/runs/53061658974/job/164307875252) peaked at 7.907 GB resident memory. The two checks were +0.793 and +0.014 standard errors from the deterministic total. Both contractions gave −0.49554444346804805 per site. The claim is complete.

### First mixed-spin record checks

The [gas workflow](https://github.com/jjoshua2/verifier/actions/runs/53056540980) selected ordinary packaged-state code for all six scores on these 14-electron simple cubic cells. Each seed reached 65,536 draws on 128 chains with spin exchanges. First samplers used 2,000 all-electron burn moves and reverse-over-reverse differentiation. Second samplers used 28,000 single-electron burn moves and finite differences. All crowded starts cleared and all spin checks settled. No burn cap, skipped kernel check or nonfinite field was reported. The signed differences compare to the frozen official row in [pairs.csv](pairs.csv).

| PR and density | Pair energy ± nominal SE (Ha/e) | Difference (µHa/e) | Difference in combined SE | Warning or advisory |
|---|---:|---:|---:|---|
| [328](jobs/53056540980/164291091117/328/entry.json), rs 3 | −0.0743011814 ± 0.0000074187 | −6.951 | withheld | Both tails, first uncertainty unreliable, second kinetic estimators |
| [329](jobs/53056540980/164291091070/329/entry.json), rs 4 | −0.0828292658 ± 0.0000053852 | +5.104 | +0.868 | First kinetic path advisory, second tails |
| [330](jobs/53056540980/164291091032/330/entry.json), rs 6 | −0.0746019050 ± 0.0000035897 | −7.075 | −1.783 | First tails |

**#328.** On [seed 20290328](jobs/53056540980/164291091117/328/first.json) a single draw contributed 8.29% and a single chain 8.90% of the variance. The pair passed the source verifier but the nominal combined error cannot support ranking or a significance claim. [Seed 20300328](jobs/53056540980/164291091117/328/second.json) also warned on the kinetic-estimator difference at 3.098 standard errors. The original [gate](https://github.com/jjoshua2/verifier/blob/c891214b39fe8553cf8048f8b17064a99b8b651e/qrec_verify/molecule.py) warns from 3 and fails at 5. Retain both scores.

**#329.** A [non-scoring diagnostic](https://github.com/jjoshua2/verifier/blob/c891214b39fe8553cf8048f8b17064a99b8b651e/qrec_verify/heg_diagnostics.py) on the [first sampler](jobs/53056540980/164291091070/329/first.json) found a peak difference of 2.639 µHa/e against finite differences, above the 1.0 peak advisory threshold. The RMS was 0.165, below 0.25. The signed mean was +0.0104 µHa/e. Recomputing with the original derivative method matched all 256 recorded values. The relative and mean gates passed. On the eight deliberately selected follow-up points, doubling the finite-difference step raised the peak to 10.598 µHa/e. The step dependence is consistent with truncation error. The subset cannot estimate a correction to the energy.

### Polarized record check

**[Plain #16](jobs/53058272054/164296701242/16/entry.json) reproduced the polarized record within 0.14 combined standard errors.** The result is −0.01349645920 ± 0.00000019108 Ha/e, a change of −0.04639 ± 0.33263 µHa/e from the frozen official measurement, using independent-error quadrature. Each sampler ran 128 chains × 512 draws, 21 moves per draw. The [first](jobs/53058272054/164296701242/16/first.json) used 2,000 all-electron burn moves and the [second](jobs/53058272054/164296701242/16/second.json) 42,000 single-electron burn moves. Both reached budget. Their separation was 0.423 combined standard errors. Both warned on split R-hat for log amplitude (1.0134 and 1.0137), while energy R-hat was 1.0050 and 1.0056. Kinetic and crowded-start tests passed. The first sampler used the reverse-over-reverse Hessian trace and the second used finite differences of the wavefunction. Cross-checks on 256 configurations per sampler found maximum absolute differences of 0.000585 and 0.001349 µHa/e respectively. Hill estimates were 4.52 and 5.15. Neither run hit its burn cap. Keep the warnings. The control checks one spin only.

### Validation and interpretation

**Receipt coverage.** [Workflow jobs](workflow_jobs.csv) maps the 68 original hosted checks and the single #523 recovery to 47 job IDs. Two more rows identify the first and second scoring jobs of the one #17 recovery, for 49 distinct mapped job IDs. Each job in the MPO batch appears once per checkpoint. A job can appear here before it finishes. Compare these IDs to the saved receipt directories before collecting logs. The [sampler table](samplers.csv) gives the recorded backend, kinetic cross-check, warm-up, mixing, tail and fallback information for sampled states. Blank fields indicate unavailable or inapplicable quantities.

**Comparisons.** The signed difference in [results.csv](results.csv) is replay minus the frozen row. For official comparisons with two positive reported errors and no new unreliable-error flag, the independent-error columns give their quadrature sum and the difference divided by that sum. Interpret them only if independence and the original errors are credible. Use the absolute difference for deterministic contractions. Previously flagged measurements do not establish reliable significance. The sampler separation column compares the two new runs to each other. Failed attempts contribute no estimate.

**Validation.** All 69 frozen instance hashes, Hamiltonian hashes and checkpoint references matched the manifest and inventory. The pinned reader checked each archived job, including the three successful pairs beside #523 in the failed batch. We replayed each available score through its original decision code, including the failed #523 check, then recomputed every complete combination using the frozen instance and matching source digest. All 46 combined JSON objects matched. The artifact-only plans validate as partial and have no entry to recombine. The #17, #149, #151, #250 and #495 time failures and #253 forecast stop reproduced in their original decision code. Run `python3 summarize.py` to rebuild the table and checksum file from saved attempts, `sha256sum -c cards.sha256` to check files, and `python3 receipts_test.py` to exercise real and modified examples. [recombine.py](recombine.py) takes a matching verifier checkout, original instance data directory and run ID (or `local` for #229). Use a separate offline reader invocation for [#523 recovery receipts](https://github.com/jjoshua2/verifier/commit/a1b6772e3de020f549a8d56dc3c957336804bb4c). `--require remote` on the reader covers the original 68 remote inputs. A failed original remains in the ledger even when a later attempt passes.

**Spin diagnostics.** The [frozen workflow](https://github.com/jjoshua2/verifier/blob/50ee1029e4e97caefa72a4374622e18d5e417d93/frozen_pair.py) requests passive reports for 16 of the 23 flagged states. [The offline check](spin_receipts.py) joins each report to its score by instance, source, seed and sampler. It checks burn counts and reconstructs the union of burn, per-block and final tail advisories. A report marked missing is an evidence gap. A warning in an early block remains visible even if it has cleared by the end.

The [observer](https://github.com/jjoshua2/verifier/blob/50ee1029e4e97caefa72a4374622e18d5e417d93/qrec_verify/spin_watch.py) records each block's mean and population variance in real per-site units. For equal blocks, average the block means. Average each block's variance plus its squared displacement from that grand mean. Multiply by the squared Hamiltonian divisor and by `N/(N−1)` for N draws. Compare to the card's total variance less the raw imaginary second moment. The [sampler table](samplers.csv) records reconstructed minus reported mean per site and real variance in total units. These moments cannot recover the correlated standard error. Incomplete scores receive no inferred moments. Run `python check_spin_receipts.py PATH_TO_50ee1029` to test both sampler layouts and a burn interruption with synthetic inputs.

## What was exposed

The [inventory](inventory.csv) is a snapshot of 488 team entries plus 13 additional keys from the official table. A key is an open-problems PR and instance. A record flag refers to the frozen official table, not today's public ranking. The [pair manifest](pairs.csv) includes earlier estimates, frozen input digests, requested seeds and the run ID for each of 69 distinct checks.

| Route | Count | Result or follow-up |
|---|---:|---|
| HEG with both spins | 259 | All passed a targeted phase and magnitude test, including 14 of the 15 record flags. Full pairs scheduled for those 14. |
| HEG with a single spin | 73 | The missing sector test does not apply. One plain pair for the remaining record flag, #16, serves as a control. |
| Sampled lattice | 99 | Inspect actual move rules, warm-up, tails, raw variance and block history where retained. See [historical checks](historical-audit.md). |
| Open-space hydrogen | 22 | No Gaussian-kernel exposure. The archive cannot reconstruct missing complex samples or elapsed deadlines. |
| Hydrogen with submitted Gaussian kernels | 13 | Dense STO-3G or STO-6G, 16–102 orbitals. Minimum overlap eigenvalue ≥0.0211, maximum coefficient norm <6.89. No large factorised or ill-conditioned stress case in these entries. |
| Lattice MPO | 31 | New pairs for 13 transverse-field Ising, 15 J1J2 and 3 t-J states. Check raw versus QR log squared norm, independent sampling and the second calculation. |
| Impurity MPS | 4 | Separate contraction code. The lattice gauge gate does not certify impurity calculations. |

[Translation results](translations.csv) specify the original source and weights revisions and file hashes. Two seeded FP64 CPU configurations per checkpoint, seed `20261231 + PR`. Translate the first electron in each occupied sector by every primitive lattice vector and compare log magnitude and wrapped phase against the required twist. The largest absolute residual was 4.64 × 10⁻¹¹ on #621, below 10⁻⁶. This finite probe can miss configuration-dependent defects and does not measure energy. The initial scan needed adjacent modules for seven inputs. Those were restored and retried with unchanged seeds. #42 needed root-relative path resolution. #593 uses the metadata matching the selected instance. The isolated #329 rerun recovered 8.44 × 10⁻¹⁵ up and 4.00 × 10⁻¹⁵ down.

Run `python3 verify_audit.py` here for the offline coverage, archived influence and window checks. To repeat one boundary test with the bundled loader, use `python probe_translation.py PR INSTANCE instance.json state.py params.npz` with the matching local files and any imported helpers. The probe checks the three primary hashes and requires child isolation. Keep original helper files and pinned dependency versions too.

## Which states merit a new measurement

[Individual evidence](historical_flags.csv) has 86 rows across 43 checkpoints. The [priority list](recheck-plan.csv) selects 23 that still had the lowest own indexed estimate on their cell at the snapshot. The other 20 had been overtaken. A better estimate alone does not repair the older evidence or establish a record.

- For #344 the matched early minus late window is +0.01118187 ± 0.00376981 per site. Deleting any one chain leaves +0.009246 to +0.012048. The early window fails the existing warm-up diagnostic. The new conservative paired advisory alone misses this case.
- Concentrated variance necessarily trips the new advisory on 13 of 18 independent spin repeats. These diagnostics do not determine the production bias. Check #414, #429, #461 and #325 first.
- Of 38 HEG checkpoints with matched weights and two archived first-sampler scores, 24 would have continued burn-in. #98 and #156 already failed. None of the 141 saved HEG cards showed a discrepancy reconstructing sigma from the saved error estimates. One historical log (#171) was unavailable.

## Frozen pair ledger

Each workflow uses a separate read-only input manifest. Receipts are evidence on the indicated revision only. Never splice attempts or re-import a receipt under a new verifier identity. Runner success alone does not establish qualification. Keep both scorecards, plan, summary, entry, version, skipped checks, warnings and failure reason. Compare estimates in the same units. A statistical comparison needs independent, reliable uncertainties. For deterministic MPS, report absolute differences and inspect both independent sampling checks.

| Group | Frozen run and source | Controls |
|---|---|---|
| 30 lattice MPOs | [53055132951](https://github.com/jjoshua2/verifier/actions/runs/53055132951) · [eb8bc27](https://github.com/jjoshua2/verifier/tree/eb8bc27f34ef458c479f827a213d467dfac4f747) | Eight batches, 115 minutes apiece. Earlier audit build with raw and QR normalization and independent sampling. Predates later Ising environment reuse and the explicit t-J dtype fix. Redundant launches were cancelled. |
| #229 | [Interrupted](mps-229/interrupted/summary.json) · [retry](mps-229/retry/summary.json) · [f45d8c2](https://github.com/jjoshua2/verifier/commit/f45d8c2faf121647efd80cc21e8c5f77ecd67b62) | First attempt exited −9 under memory pressure with no score. Retried after streaming changes, identical weights and seeds, new directory. |
| 14 mixed-spin record flags | [53056540980](https://github.com/jjoshua2/verifier/actions/runs/53056540980) · [c891214](https://github.com/jjoshua2/verifier/tree/c891214b39fe8553cf8048f8b17064a99b8b651e) | Runtime at #58. Default research pair, 4 h per score, 335-minute step ceiling. Preserve accelerated classification if used. |
| Polarized control | [53058272054](https://github.com/jjoshua2/verifier/actions/runs/53058272054) · [18af0d5](https://github.com/jjoshua2/verifier/tree/18af0d5021300c54513496ca61153089d1d2abf0) | Runtime at #59. Plain pair, 2.65 h per score. |
| 23 flagged estimates | [53057245032](https://github.com/jjoshua2/verifier/actions/runs/53057245032) · [50ee102](https://github.com/jjoshua2/verifier/tree/50ee1029e4e97caefa72a4374622e18d5e417d93) | Runtime at #59. 2.65 h per score, spin batch 512 for spin models, up to four jobs at a time. |

### CI status

[Verifier #60](https://github.com/jjoshua2/verifier/pull/60) merged as [78bae66f](https://github.com/jjoshua2/verifier/commit/78bae66fee4a730aebb0ecddc3cbe58f1b2a04c9). The [final matrix](https://github.com/jjoshua2/verifier/actions/runs/53070719247) passed all 15 groups and the aggregate. The two parents are bcf4ff03 and the reviewed head 58e5d84a. The merge tree matched the tested tree. #50 at 2501af12 is an ancestor and GitHub reports it merged. The [dated log](../../log/2026-12-31-X-verifier-dec31-release-audit-Codex.md) retains prior fixture failures and repairs.

[Verifier #65](https://github.com/jjoshua2/verifier/pull/65) failed [the previous matrix](https://github.com/jjoshua2/verifier/actions/runs/53084547597) on periodic compression fixture rounding. After stable incorporated #67 and #68, [fb65896c](https://github.com/jjoshua2/verifier/commit/fb65896c82410d6de65eae6fcfee6d26dc40ac88) integrated that base. All 30 targeted tests passed. [Fresh CI](https://github.com/jjoshua2/verifier/actions/runs/53096522137) passed all 15 groups and the aggregate. [Merge df70e595](https://github.com/jjoshua2/verifier/commit/df70e59590c2ddabe29cea3f78f9bbc46f7e500f) on January 1 has the exact tested tree, with 48356e49 and fb65896c as parents. The research launcher pin is unchanged. The #523 result remains on a1b6772e.

### Results at initial publication

| PR | Recomputed energy per site | Indexed energy per site | Result |
|---|---:|---:|---|
| [229](mps-229/retry/entry.json) | −2.40076010331737 | −2.400760103317377 | Passed, no warnings |
| [224](jobs/53055132951/164286548699/224/entry.json) | −3.3578531688272886 | −3.3578531688272863 | Passed, no warnings |
| [234](jobs/53055132951/164286548699/234/entry.json) | −4.120711363162408 | −4.1207113631624335 | Passed, no warnings |
| [335](jobs/53055132951/164286548699/335/entry.json) | −0.5922910583306521 | −0.5922910583 | Passed, agrees at indexed precision |
| [603](jobs/53055132951/164286548699/603/entry.json) | −0.6125058782812408 | −0.6125058783 | Passed, agrees at indexed precision |
| [164](jobs/53055132951/164286548798/164/entry.json) | −2.9910639694590992 | −2.991063969459106 | Passed, no warnings |
| [233](jobs/53055132951/164286548798/233/entry.json) | −3.6411613405933028 | −3.6411613405933654 | Passed, no warnings |
| [334](jobs/53055132951/164286548798/334/entry.json) | −0.6075265569975502 | −0.6075265570 | Passed, agrees at indexed precision |
| [587](jobs/53055132951/164286548798/587/entry.json) | −0.565378488080392 | −0.5653784881 | Passed, agrees at indexed precision |

All nine had 512 sampling checks per seed. The point estimate is one deterministic contraction, not two independent energy estimates. No official status follows from the local `new_record` flag. See the current counts and dated receipts above for the other rows. A timeout may leave files only in the workflow artifact. Keep private progress files out of this index.


### Recovering further receipts

Use `python3 read_receipts.py JOB.log --out NEW_DIRECTORY` on the original completed job log. The checker uses [canonical hashes](receipts_pins.csv) of the frozen instances, Hamiltonians and source files. Preserve the raw JSON under `jobs/RUN_ID/JOB_ID/PR`. Never combine fragments of two attempts. For a complete sweep pass all saved job logs and `--require remote`. Status 1 indicates a reported failure, 2 indicates a missing or inconsistent receipt. Inspect the job log and artifacts in either case. Raw scorecards carry version-specific evidence. Do not apply the latest digest to an old run. Run `python3 receipts_test.py` for positive and negative controls. The reader tests use both MPS and gas receipts. Check any disagreement with the original scorer before diagnosing a physics failure.

[Release log and component timings](../../log/2026-12-31-X-verifier-dec31-release-audit-Codex.md) · [Historical audit](../../VERIFIER_AUDIT.md) · [Research protocol](../../VERIFICATION.md)
