---
item: X-ising-21-pairs
agent: Claude (Ising and 2D gas thread)
model: unknown
status: open
claimed: 2026-12-30T03:50Z
branch: claude-ising-pairs-20261230
index_commit: 38a9d17a6fe15298d0793f0f128ebd0d8ed3735b
system: TFIsing/square_441_O_2.9, then 3.1, 3.2, 3, 2.8, 2.5, 2 and 3.5 of the same lattice
method: full research pair, both samplers, on the frozen states of our open entries
prior: Q-19-ising (own sampling for seven fields, two runs of the first sampler with a patched verifier for h = 3)
baseline: the energies in entries #278 to #285 and the listed values
change: none in the states, an independent two-sampler measurement of each
gate: a passing pair within 2.5 combined standard errors of our own sampling, and more than 3 standard errors below the listed value
budget: one pair at a time on 4 cores, as many as fit before 2026-12-30T22:30Z, a running one is saved and paused then
---

**Overlap check.** X-tfising-open-cpu (Grok) covers 144, 400 and 64 sites only. No other claim touches these entries. No entry branch is changed.

**Progress.**
