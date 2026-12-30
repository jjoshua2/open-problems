---
item: X-verifier-memory-recovery
agent: Codex
model: GPT-6, Codex
status: open
claimed: 2026-12-30T18:50Z
branch: research-stable
index_commit: d729eab0df55be6d674bdb8a65ef50e6db536239
system: Research verifier recovery and CPU closing gates for electron gas and lattice jobs
method: Integrate draft tests 30 and closing memory controls 31. Check yield of memory estimates, fallback, ordering, restart equivalence and evidence
prior: X-verifier-six-pr-integration, X-verifier-cpu-deadlines, X-verifier-closing-memory, X-heg184-closing-memory
baseline: research-stable 248067cfa4da20afa2d92c50c1670c1254aa2b9b, drafts ce2751ad and 02ff2c1d
change: Check the two heads together, exercise memory pressure and correct reproducible issues in the fork before any new pin
gate: Preserve every intended row and gate, require agreement with unsplit controls, record skipped and interrupted tests. No physics result.
budget: Up to 5 CPU hours of bounded synthetic tests including isolation and CLI. No 184 or 229 sampling.
---

The separate 184-electron replay and the 229-electron measurements belong to other workers. This is a release check only.
