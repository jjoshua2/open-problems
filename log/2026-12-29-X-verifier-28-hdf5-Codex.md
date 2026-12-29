---
item: X-verifier-28-hdf5
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-29
branch: heg-crowded-starts-20261229
index_commit: cf03bdff351eb8937b5676b27092051753de4beb
system: Verifier regression fixtures for HEG crowded starts and HDF5 research checks
method: Run the research and crowded-start tests from verifier PR 28 with h5py available
prior: X-verifier-heg-crowded-starts, X-verifier-fast-resume-integration
baseline: Research-stable c33ce403b20e71c6776f03eab727efa4cd9f1f0a and the reported missing h5py on PR 28
control: The rebased draft at 8c5723277fb390aad60d624158f84df8dc7eb663, its unchanged test files and the installed HDF5 binding
comparison: 73 research tests including the complex MPS local energy and 17 crowded-start tests passed on the draft alone
retry: After PR 14 and conflict resolution, repeat on the combined tree. Exercise both compiled and packaged paths and confirm skipped checks stay visible in both cards and the summary.
outcome: helped
evidence: diagnostic
evaluator: jjoshua2/verifier PR 28 8c5723277fb390aad60d624158f84df8dc7eb663
artifacts: audit/fast-resume/pr28.json
commit: 8c5723277fb390aad60d624158f84df8dc7eb663
pr: https://github.com/jjoshua2/verifier/pull/28
---

## Crowded starts with h5py installed

[Reservation](../claims/X-verifier-28-hdf5.md) · [Test IDs, command and hashes](../audit/fast-resume/pr28.json) · [Original study](2026-12-29-X-verifier-heg-crowded-starts-CLAUDE.md)

The [rebased draft](https://github.com/jjoshua2/verifier/commit/8c5723277fb390aad60d624158f84df8dc7eb663) shares base
`c33ce403` with the pinned scorer. I checked the Git blobs of all seven changed files and
the original research and MPS test modules before running the two suites together on Linux
with h5py 3.16.0, Python 3.12.16, JAX x64 and one BLAS and OpenMP thread.

| Attempt | Checks | Outcome |
|---|---|---|
| Dependency recheck | All 73 tests in test_research.py | Pass, including test_mps_complex_local_energy |
| Crowded starts in the same pytest run | All 17 tests in test_heg_crowding.py | Pass, including unchanged measurement on both sampler paths and refusal on a synthetic hidden mode |

The combined test command took 664.59 seconds. Six JAX deprecation warnings. No skips. These checks use test fixtures.
They do not repeat the real 114-electron study or measure the 184-electron pair.

**Qualification caveat.** A clear result passes. The synthetic hidden mode fails.
[Unavailable, skipped and borderline results warn](https://github.com/jjoshua2/verifier/blob/8c5723277fb390aad60d624158f84df8dc7eb663/qrec_verify/heg_crowding.py#L234-L273).
The [scorer](https://github.com/jjoshua2/verifier/blob/8c5723277fb390aad60d624158f84df8dc7eb663/qrec_verify/continuum.py#L928-L955)
allows a warning to qualify if the other checks pass and the score reaches budget.
Read the actual verdict on each scorecard before describing a state as clear.
This draft is separate from PR 14. Leave it out of the research pin until the combined tree is tested.
