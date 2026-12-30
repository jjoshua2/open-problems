---
item: X-spin-634-pivot-scan
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-30T19:02Z
branch: research-spin-pivot-20261230
index_commit: 0d7bc7d0bea40c4662545ef624d52583cf0e38c7
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Reduce pivot scan and update cost on the square 196 determinant guide with identical arithmetic and unchanged independent dense checks
prior: X-spin-634-burn-kernel, X-spin-634-lazy-guide, X-spin-634-private-recovery
baseline: 248067cfa4da20afa2d92c50c1670c1254aa2b9b, signed state f6b0b5d874c2d1c7f3eb075d57172647de68944b for submission 35544e56dcf131e3e9c668c036489b79feea6de9
change: Profile scan, row and dense operations on archived paths. Preserve pivot tie behavior and chronological updates. Keep all thresholds, corrections and probes.
gate: Use seed 1963031 for development, 1963037 for a held-out 4096-path alternating comparison and decision replay. Require byte equality of endpoints, metadata and decision streams plus at least 5 percent lower median mixed CPU with paired 95 percent interval favoring candidate. Confirm with independent full-width steps on seed 1963039 before recommending.
budget: One CPU for microbenchmarks, no more than 2 CPU hours overall. No new pair or changes to live work. Stop on held-out mismatch or failed speed gate.
---

The separate recovery claim owns the live score. This diagnostic only uses frozen public files.

**Closed December 30.** [Results](../log/2026-12-30-X-spin-634-pivot-scan-Codex.md). Passed the declared gate on AVX-512. The x86-64-v3 compilation showed the need for a [separate width check](X-spin-634-vector-width.md). The active pair did not change.
