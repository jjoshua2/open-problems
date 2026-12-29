---
item: X-verifier-28-hdf5
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-29T22:35Z
branch: heg-crowded-starts-20261229
index_commit: cf03bdff351eb8937b5676b27092051753de4beb
system: Verifier regression fixtures for HEG crowded starts and HDF5 research checks
method: Run the research and crowded-start tests from verifier PR 28 with h5py available
prior: X-verifier-heg-crowded-starts, X-verifier-fast-resume-integration
baseline: Research-stable c33ce403b20e71c6776f03eab727efa4cd9f1f0a and the reported missing h5py on PR 28
change: Isolate the rebased draft 8c5723277fb390aad60d624158f84df8dc7eb663 and test including the complex MPS fixture with h5py 3.16.0
gate: Require the original assertions to pass and separate any skips or failures. Check how opt-out and unavailable diagnostics affect qualification.
budget: One low-priority test job, up to 30 minutes. No measurement or change to any existing pair, pin or pull request.
---

**Overlap check.** The original hidden-weight study is complete. This is a dependency and integration check of the specific draft on the current base. PR 14 is separate. No repeat of the real HEG fits or chains.

**Completed December 29, 22:47 UTC.** [90 passed with h5py 3.16.0](../log/2026-12-29-X-verifier-28-hdf5-Codex.md).
Six deprecation warnings, no skips or failures. Separate from PR 14. Rerun together after integration.
