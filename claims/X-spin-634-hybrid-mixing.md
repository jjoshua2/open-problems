---
item: X-spin-634-hybrid-mixing
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-29T17:04Z
branch: research-spin-production-20261229
index_commit: ce1633317b58e21715161ef831c7d5734a3913f8
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Verifier hybrid parallel tempering production, 256-chain mixing and cost diagnostics
prior: X-sq196-06-634-guided-burn-timing, X-sq196-06-634-research-pair, verifier PR 11 signed control and 32-chain timing
baseline: open-problems f6b0b5d874c2d1c7f3eb075d57172647de68944b square.dat, ordinary PT on research-stable fef38111
change: Run verifier PR 11 at full width on separate archived starts and evaluate further reductions in cost per effective draw
gate: At least 2x fewer seconds per sweep at comparable throughput, no frozen physical chains, exact sector and probability checks within 1e-8, compare signed calibration to exact within 3 SE and inspect split R-hat, ESS and drift on square proxies. Withhold recommendation if evidence of poor mixing.
budget: 32 hybrid sweeps at 256 x 16 with separate seed, up to two additional fixed-work kernel pilots or controls and small correctness tests. Stop on accuracy failure. Screen only, no pair or ranking.
---

**Overlap check.** X-sq196-06-634-cpu-long-pair owns the live pair. X-spin-tail-stability covers burn and tail diagnostics. The open frustrated 196/324 claim covers physics candidates. This is a separate verifier production diagnostic. No entry changes, blind trials or use of live samples.

**Progress.** 2026-12-29. Reserve isolated mixing and timing tests on the archived C host.

2026-12-29. [Results](../log/2026-12-29-X-spin-634-hybrid-mixing-Codex.md) recorded. The log-amplitude R-hat failed on the short history. See [the physical refresh test](X-spin-634-physical-refresh.md) for the distinct follow-up.
