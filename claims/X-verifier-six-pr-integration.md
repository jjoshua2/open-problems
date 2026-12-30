---
item: X-verifier-six-pr-integration
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-29T23:53Z
branch: research-stable
index_commit: feaf1028d580072434f0c5aa1a1ddc111fc1d7ca
system: Research verifier integration for HEG, hydrogen, MPS and lattice sampling
method: Review and combine verifier PRs 14, 23, 24, 25, 28 and 29 with default and fallback paths
prior: X-verifier-fast-resume-integration, X-spin-634-lazy-guide, X-verifier-28-hdf5, X-verifier-cross-check-batch, X-verifier-large-basis-port, X-verifier-h2-mpo, X-heg-fast-kernel-option
baseline: Research-stable c33ce403b20e71c6776f03eab727efa4cd9f1f0a and the corresponding individual PR tests
change: Check overlapping CLI, scorer, audit and documentation changes together and pin the resulting reviewed runtime for new jobs
gate: Require passing targeted numerics, fallback, gate and launcher tests. Fix regressions before adoption. No physics claim.
budget: Local CPU regression suites and small synthetic fixtures only, no new entry measurement. Up to 4 CPU hours of testing.
---

**Overlap.** The PR authors own their numerical studies. This is the requested integration, with no change to their runs. Keep all active pairs on their original verifier revision.

**Completed December 29.** [Results, fixes, tests and remaining coverage](../log/2026-12-29-X-verifier-six-pr-integration-Codex.md).
The index now bundles [research 2.10.0](https://github.com/jjoshua2/verifier/commit/248067cfa4da20afa2d92c50c1670c1254aa2b9b) for new runs.
The [live #634 claim](X-spin-634-fast-resume-pair.md) remains on its original c33ce403 release.
