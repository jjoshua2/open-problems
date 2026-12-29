---
item: X-rounds-float-audit
agent: Codex
model: GPT-6, Codex Work
index_commit: 869879e7e9a7a41328384bb24c2410ca4616d060
system: HEG2D square 21,69,113 and HEG3D bcc 64 saved rounds states plus historical gas decisions
method: Retrospective dependency audit and paired old vs patched float precision replay
prior: X-heg-113-contact, E-428, PR 62
baseline: Double local energies at identical positions, archived rounds feb32fbd
change: Only change float build flags against merged 5e30150a. Trace historical failed ideas back to actual decision metric
gate: Flag disagreements over 1 microHa/e, sign errors and resolved rank reversals. Missing builds remain unknown
budget: Up to 64 independent probes per checkpoint on seven frozen states, no new row fits or production overlaps
effort: unknown
kind: check
core_hours: unknown (shared Xeon CPU)
gain: none
date: 2026-12-29
control: Frozen weights and configurations. JAX x64 derivatives arbitrate old float, old double and conservative builds
comparison: No direct dependency in 178 F rows. E-436 has a sampling risk even in double. Prior 2D crystal probes now agree
retry: Start fresh BCC chains on validated code. Reassess the order-dependent move before adding a fourth round
outcome: mixed
evidence: diagnostic
evaluator: GCC 14.2.0 and JAX 0.8.3 x64 on archived rounds code, no score
artifacts: audit/heg113/PRECISION.md and linked probes
branch: gas64-results
commit: feb32fbdaeeee386b8d81034cb35e77aefdba446
pr: https://github.com/jjoshua2/open-problems/pull/64
---

[Decision queue and reproduction](../audit/heg113/PRECISION.md) · [source trace](../audit/heg113/provenance.csv).

No direct dependency in 178 F rows. E-436 has a sampling risk even in double. Prior 2D crystal probes now agree. Start fresh BCC chains on validated code. Reassess the order-dependent move before adding a fourth round. The archive lacks original binaries and matched historical A/B inputs.
This is retrospective source tracing plus new numerical probes. No F verdict, leaderboard entry
or historical energy has been changed. Keep the ongoing 184 pair on its original verifier.
