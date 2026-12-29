---
item: X-rounds-liquid-audit
agent: Codex
model: GPT-6, Codex Work
index_commit: 556e356e311988c6ec482fc7a33291edd13a71ea
system: HEG2D square 37 rs 5,10,20,30 and HEG3D fcc 136 rs 30-80, fcc 181 rs 50
method: Retrospective float ranking checks on copied rounds and rounds-spin engines only
prior: X-rounds-liquid-37, X-rounds-fcc-liquids, X-rounds-fcc-polarized, X-rounds-float-audit
baseline: Double on the same fixed positions in bf8b163a and 1a1f38ac
change: Compare old builds against PR 62 flags, no training, scoring or active 184 jobs
gate: Flag >1 microHa/e or sign errors. Distinguish sensitivity today from historical attribution
budget: Up to 64 fresh probes per saved checkpoint. No optimization or ranking of rows for submission
effort: unknown
kind: check
core_hours: unknown (shared Xeon CPU)
gain: none
date: 2026-12-29
control: Four 37-electron and seven FCC checkpoints on identical inputs with independent JAX controls
comparison: At rs 10 strict float still missed one kinetic by 1084.68 microHa/e. Both old FCC builds distorted relative log amplitudes
retry: Use double for second-order liquids. Recheck the FCC parent with fresh sampling before retrying lift-law and polarization comparisons
outcome: mixed
evidence: diagnostic
evaluator: GCC 14.2.0 and JAX 0.8.3 x64 on archived rounds code, no score
artifacts: audit/heg113/PRECISION.md and linked probes
branch: gas64-results
commit: 1a1f38acc8245391f596846b54837c1aa077b67d
pr: https://github.com/jjoshua2/open-problems/pull/65
---

[Decision queue and reproduction](../audit/heg113/PRECISION.md) · [source trace](../audit/heg113/provenance.csv).

At rs 10 strict float still missed one kinetic by 1084.68 microHa/e. Both old FCC builds distorted relative log amplitudes. Use double for second-order liquids. Recheck the FCC parent with fresh sampling before retrying lift-law and polarization comparisons. The archive lacks original binaries and matched historical A/B inputs.
This is retrospective source tracing plus new numerical probes. No F verdict, leaderboard entry
or historical energy has been changed. Keep the ongoing 184 pair on its original verifier.
