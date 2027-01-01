# December 31 verifier audit and frozen rechecks

The [research runtime](../../VERIFICATION.md) includes the [integration](https://github.com/jjoshua2/verifier/pull/58) and [final derivative and kernel checks](https://github.com/jjoshua2/verifier/pull/59).
[Gas sampling receipts](https://github.com/jjoshua2/verifier/pull/61) and [Gaussian evidence](https://github.com/jjoshua2/verifier/pull/62) are included at [bcf4ff03](https://github.com/jjoshua2/verifier/commit/bcf4ff03aa443d658e4a337144ad6b573a8effc7).
The upstream rehearsal stays at `83528b6f`. Existing runs keep their original verifier. No historical score, official record, entry branch or live sampler was changed.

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

All nine had 512 sampling checks per seed. The point estimate is one deterministic contraction, not two independent energy estimates. No official status follows from the local `new_record` flag. All other rows remain pending until a dated receipt is added. A timeout may leave files only in the workflow artifact. Keep private progress files out of this index.


### Recovering further receipts

Use `python3 read_receipts.py JOB.log --out NEW_DIRECTORY` on the original completed job log. The checker uses [canonical hashes](receipts_pins.csv) of the frozen instances, Hamiltonians and source files. Preserve the raw JSON under `jobs/RUN_ID/JOB_ID/PR`. Never combine fragments of two attempts. For a complete sweep pass all saved job logs and `--require remote`. Status 1 indicates a reported failure, 2 indicates a missing or inconsistent receipt. Inspect the job log and artifacts in either case. Raw scorecards carry version-specific evidence. Do not apply the latest digest to an old run. Run `python3 receipts_test.py` for positive and negative controls. The initial reader tests used MPS fixtures. Check a genuine sampled receipt against its own scorer before interpreting a reader discrepancy as a physics failure.

[Release log and component timings](../../log/2026-12-31-X-verifier-dec31-release-audit-Codex.md) · [Historical audit](../../VERIFIER_AUDIT.md) · [Research protocol](../../VERIFICATION.md)
