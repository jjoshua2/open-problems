---
item: X-fcc136-mixedburn
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T03:31Z
branch: gas-warm-control
index_commit: 74af36c8093a9ff78485718514d89c8ff72f30d4
system: HEG3D/fcc_136_P_85_51_30
method: Trace archived uniform launches and test whether interleaving plain moves prevents low log-amplitude starts at fixed warm-up length
prior: E-437, X-fcc136-robust and X-fcc136-warm. Four early very low log amplitudes across three spent banks. Separate from the 200 vs 600 drift test
baseline: #465 parent 6f1ba272 with strict fd7178a1. Freeze the 20 block step widths of pilot 1363011 and test stall as log amplitude below -200
change: 20 blocks of ten drift proposals vs seven drift and three plain per block at the same fixed schedule. Same initial positions. Independent production step of ten drift and ten plain in each. No chain selection
gate: Primary paired difference in fraction below -200 after 200 proposals. Require exact two-sided paired sign test p below 0.01 and fewer stalls on mixed. Secondary first observation and log path. Diagnostic only
budget: Reconstruct the three spent launch histories to their first sample. Seed 1363031 for 128 new paired starts. One retained parent energy each per arm. No extrapolation to a verified score. No change to X-fcc136-warm
---

**Closed 2026-12-30 UTC.** 18 of 128 low after 200 drift-only moves vs zero with the mixed schedule. This is a launch result only. [Log and evidence](../log/2026-12-30-X-fcc136-mixedburn-Codex.md).
