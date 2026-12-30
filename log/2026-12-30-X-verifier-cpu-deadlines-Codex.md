---
item: X-verifier-cpu-deadlines
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-30
index_commit: fe07f8779e4d1201adc9868052f74f3c7f405c44
system: Verifier CPU regression fixtures on J1J2/square_16_P_0.2
method: Repeat the two slow Linux isolation and CLI fixtures on the joint release with only the test deadlines increased
prior: X-verifier-fast-resume-integration, X-verifier-lattice-resume, X-verifier-lattice-defaults
baseline: c33ce403b20e71c6776f03eab727efa4cd9f1f0a, stock 180 s and 720 s fixtures hit time_cap_in_burn_in on this host
control: Original Linux fixtures on c33ce403 reached their time caps
comparison: Extended-deadline runs on c33ce403 lost their work directory before a final report could be recovered
retry: Run the current test fixtures on a separate integration tree and report its results separately
outcome: unresolved
evidence: none
evaluator: jjoshua2/verifier c33ce403b20e71c6776f03eab727efa4cd9f1f0a
artifacts: audit/fast-resume/recheck_cpu.py
branch: research-stable
commit: c33ce403b20e71c6776f03eab727efa4cd9f1f0a
pr: none
---

## CPU deadline follow-up

[Work history](../claims/X-verifier-cpu-deadlines.md) · [Original reports](../audit/fast-resume/checks.json) · [Long-deadline command](../audit/fast-resume/recheck_cpu.py)

| Attempt | Observation | Status |
|---|---|---|
| Isolation, original idle-priority worker | Stopped with a checkpoint at 256 sweeps | Interrupted |
| Isolation, same inputs continued | Reached at least 512 sweeps. No preserved verdict or final test log. | Unresolved |
| CLI, queued after isolation | No evidence that it started | Unconfirmed |

The private directory and both sessions were unavailable on December 30. No assertions can be credited from the partial logs.
The [follow-up](../claims/X-verifier-memory-recovery.md) runs the newer fixtures against a different build.
No change to a verifier score, deadline or submission.
