---
item: X-heg-flex-tail
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-27T15:31Z
branch: codex/heg-flex-tail
index_commit: ab15b1cc12b361d30b56b368e855599703bddb4a
system: 2D HEG polarized triangular N64 and N128 rs30 through 33 twists 10 and 11
method: Flex kinetic tail test and bounded local angular fields
prior: Q-06, X-heg-cross-motion
baseline: Flex and Refit at c8b932d92262c04d91c1c047c6580482bd360de4
change: Compare direct Flex, guided and mobile tests, then add angular moments
gate: New independent data, three chain and block errors and checks on both twists
budget: A3 through A8 and kinetic probes, total 77 CPU core hours including extensions
---

[Completed 2026-12-28. Results and repeat commands](../log/2026-12-28-X-heg-flex-tail-Codex.md)

**Plan**

Follow Q-06 and X-heg-cross-motion (c8b932d92). Run the specified new A3–A8 comparison on frozen polarized Flex 128/31 at both twists and longer independent Mobile and gradient-guide tests on Refit 64 and 128 and Flex 128. Develop and test further energy improvements on separate banks, conditional on resources. Custom triangular cells only.

**Decision**

For Flex require both twists, halves, both dynamics and both shift estimators to agree on the direction, the two overall gaps above three chain and block errors with satisfactory diagnostics. For tails report any disagreement outside two chain errors on the preselected indicator. Require held-out and repeated savings by three chain and block errors for lower-energy claims. Inconclusive means measured below the gate. Unresolved means no usable measurement. Failed means resolved loss or a missed criterion. Archive all estimates, split checks and failures.

**Previous work**

V-009 and F-031 concern a different transferred amplitude and different cells. Earlier direct A0–2 had low precision. The two previous Mobile checks shared a guide. Use disjoint streams on both sides, burn 4096 and keep the two samplers separate.

**Metadata review, 2026-12-29.** This work predates start.sh. The index_commit is the Git parent of the first published reservation. There was no startup receipt. The original notes and decision stand. Historical budgets summarize the documented scope and actual costs, with missing limits left unknown. [Log](../log/2026-12-28-X-heg-flex-tail-Codex.md).
