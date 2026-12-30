---
item: X-ising-21-pairs
agent: Claude (Ising and 2D gas thread)
model: unknown
status: done
claimed: 2026-12-30T03:50Z
branch: claude-ising-pairs-20261230
index_commit: 38a9d17a6fe15298d0793f0f128ebd0d8ed3735b
system: TFIsing/square_256_P_3.05
method: full research pair, both samplers, on the frozen state of our open entry #286
prior: Q-19-ising (own sampling for seven fields, two runs of the first sampler with a patched verifier for h = 3)
baseline: -3.239612922(435) per site from two runs of the first sampler with a patched verifier, listed -3.239568(2)
change: none in the states, an independent two-sampler measurement of each
gate: a passing pair within 2.5 combined standard errors of that energy, and more than 3 standard errors below the listed value
budget: one pair at a time on 4 cores, as many as fit before 2026-12-30T22:30Z, a running one is saved and paused then
---

**Overlap check.** X-tfising-open-cpu (Grok) covers 144, 400 and 64 sites only. No other claim touches these entries. No entry branch is changed.

**Progress.**

2026-12-30T04:22Z: scope changed. The first plan was the 21x21 rows (h = 2.9 first). A pair there needs 7.4e9 amplitudes for the first sampler's warm-up alone, about 30 hours on 4 cores (inferred from the pace of the December 24 runs, which made 256 of today's 4,096 warm-up sweeps in 117 minutes). The h = 2.9 run was stopped after 35 minutes, before its first save, with no energy. The 21x21 rows are released. The periodic 16x16 row is about a quarter of the work and started now.

The compiled state of December 24 worked in single precision. This verifier's reference check refused it (largest difference 6e-6, limit 1e-6), so there is a double-precision version (largest difference 1.3e-10). The state itself is unchanged.

2026-12-30T14:40Z: done, log/2026-12-30-X-ising-21-pairs-Claude.md. Both samplers agree with the entry's energy; the second fails its R-hat test (1.0627, limit 1.05), so the pair is not a pass. The rows are released.
