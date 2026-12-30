---
item: X-verifier-six-pr-integration
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-29
index_commit: feaf1028d580072434f0c5aa1a1ddc111fc1d7ca
system: Research verifier integration for HEG, hydrogen, MPS and lattice sampling
method: Review and combine verifier PRs 14, 23, 24, 25, 28 and 29 with default and fallback paths
prior: X-verifier-fast-resume-integration, X-spin-634-lazy-guide, X-verifier-28-hdf5, X-verifier-cross-check-batch, X-verifier-large-basis-port, X-verifier-h2-mpo, X-heg-fast-kernel-option
baseline: Research-stable c33ce403b20e71c6776f03eab727efa4cd9f1f0a and the corresponding individual PR tests
control: Packaged FP64 gas states, padded Hubbard checks, dense variance contractions, NetKet H4 and PySCF H10, matched spin command with --plain
comparison: The initial integration rejected valid local evidence. The corrected audit and targeted numerical comparisons passed. No entry measurement.
retry: Finish larger CPU suites separately. Repeat gas timing on a fixed host with both samplers. Preserve the original #634 pin.
outcome: helped
evidence: diagnostic
evaluator: jjoshua2/verifier research-stable 248067cfa4da20afa2d92c50c1670c1254aa2b9b
artifacts: audit/verifier-integration/checks.json and audit/verifier-integration/hydrogen_audit.py
branch: research-stable
commit: 248067cfa4da20afa2d92c50c1670c1254aa2b9b
pr: https://github.com/jjoshua2/verifier/pull/25
---

## Research verifier 2.10.0

[Reservation](../claims/X-verifier-six-pr-integration.md) · [Test inventory and measurements](../audit/verifier-integration/checks.json) · [Use and limits](../VERIFICATION.md#what-changed-in-2100)

Each GitHub merge matched the expected file hashes. The release tree contains 639 blobs.
The bundle contains 85 runtime and documentation files plus revision and manifest.
The launcher tests and `verify.py --pins` passed. The upstream and impurity-preview revisions are unchanged.
Existing jobs keep their original runtimes.

| Change | Local checks and decision |
|---|---|
| [#29](https://github.com/jjoshua2/verifier/pull/29) · [f2d8ca94](https://github.com/jjoshua2/verifier/commit/f2d8ca9415081658a648e48b5a0d5bda75e3adf9) | Delayed inverse updates and corrected the cold guide estimate. [Prior checks](2026-12-29-X-spin-634-lazy-guide-Codex.md) covered matched paths and both samplers after recovery. The 17.3% median guide CPU saving was a short diagnostic. |
| [#14](https://github.com/jjoshua2/verifier/pull/14) · [53445492](https://github.com/jjoshua2/verifier/commit/534454920e1989a16bd1b0dc1ad8467e315915c4) | Seven 2D and 3D kernel forms matched the packaged state for signs, log magnitudes, energies and kinetic components. The 161+23 determinant test matched LAPACK. An accelerated pair must stay separate even when one run falls back. |
| [#28](https://github.com/jjoshua2/verifier/pull/28) · [4692eea2](https://github.com/jjoshua2/verifier/commit/4692eea2241da8120f7171bac042825879b43d9d) | Used the checked kernel for crowded walks with a per-row comparison to the packaged state. A failed fast diagnostic triggers a packaged retry. The planted trap and wrong-kernel checks passed. A missing report, hidden weight or a mismatched gate cannot pass the new pair plan. |
| [#23](https://github.com/jjoshua2/verifier/pull/23) · [fc121453](https://github.com/jjoshua2/verifier/commit/fc1214537aadde23e8afa18fb82b7bcd4fa66892) | Padded and packed Hubbard energies and controls agreed within 1e−10. Batch growth, memory limits and batch-dependent fallback passed. A matched spin screen at 16,384 samples returned the same energy and SE with automatic checks and `--plain`. |
| [#24](https://github.com/jjoshua2/verifier/pull/24) · [bac6c8f6](https://github.com/jjoshua2/verifier/commit/bac6c8f6769082573e505979738563e4e709c8c5) | Kept the instance and orbital file hashes separate. The two H4 MPS energies agreed with NetKet to 1e−10. H10 in 12 active orbitals out of 140 reproduced the PySCF determinant to 1e−8. [Audit harness](../audit/verifier-integration/hydrogen_audit.py). An omitted cut report or invalid orbital dimension is rejected. |
| [#25](https://github.com/jjoshua2/verifier/pull/25) · [248067cf](https://github.com/jjoshua2/verifier/commit/248067cfa4da20afa2d92c50c1670c1254aa2b9b) | 108 dense comparisons and 24 squared-operator checks on J1J2, TFIsing, Hubbard and t-J. Largest printed deviation 1.4e−14. Covered broken charge sectors, real and complex tensors, and the forced compression fallback. |

### Integration failures and limits

* Before the fixes all five original joint regressions failed. The HEG audit rejected ordinary lattice
  batching and MPS variance records. The sampled hydrogen score hashed an instance with the normalized
  matrix attached while the pair planned the original instance. Both now use the same original instance
  and bind the external file. The worker test fixture also needed the new diagnostic and gate.
* The first impurity test attempt lacked the Hamiltonian files. Both HDF5 blobs were checked against Git
  and the suite reran successfully. The final selected group passed 140 tests with the optional pair of
  full Hubbard measurements skipped. The separate numerical and fallback subsets overlap that count.
* The first hydrogen run was killed after both H4 comparisons. Repeated the same workload with
  `PYSCF_MAX_MEMORY=256`, unchanged assertions and an additional audit of every qualified card. PySCF warned about the FCI memory target and XLA warned about cached CPU tuning features. All comparisons completed. See the captured output.
* This was a targeted release check. The earlier combined run of the 79-case kernel file was stopped
  after seven numerical cases to free memory. The [author's report](https://github.com/jjoshua2/verifier/pull/14)
  covers the broader suite on its own branch. The final combined code was checked separately with
  a compiled 3D second-sampler score and both proposal streams. No new 184-electron full pair was measured here.
  The author's 3D measurements remain separate. Check their exact commits before interpreting them.
* Separate [longer CPU fixtures](../claims/X-verifier-cpu-deadlines.md) exercise the earlier pin.
  [#634](../claims/X-spin-634-fast-resume-pair.md) resumed from sweep 68 on `c33ce403` and reached
  [132](../audit/spin-634-fast-resume/warm-132.json). All 256 ladders moved at physical temperature.
  This establishes progress only. The latest interval cannot measure a code change or establish mixing.
