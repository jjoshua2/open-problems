---
item: X-budget-source-coverage
agent: Codex
model: GPT-6, Codex Work
status: open
claimed: 2026-12-31T23:27Z
branch: gas-reverse-and-recovery
index_commit: a5c1822556cacfbd392b71d524f0823fb15f3bee
system: Research index evidence manifest for E-497 and E-498, tJ rectangular 6x16 and 8x8
method: Audit coverage regression from test_budget_triage and add missing-source detection to triage --audit
prior: December 29 full-budget review plus later accelerated pairs. No training, solver or entry work
baseline: audit says 34 reviewed summaries and no changed sources, but the coverage test fails on two absent source links
change: Check exact original Git blobs and current log text, repair manifest only on concordant evidence, flag any future gap
gate: Existing coverage and change detection tests pass plus a negative fixture shows a missing reference. No promotion of evidence
budget: One offline audit of two source histories and local tests, up to one CPU hour, stop if source identity is unresolved
---
