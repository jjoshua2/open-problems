---
item: X-fcc136-mixedcheck
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T03:56Z
branch: gas-warm-control
index_commit: 236be0fcf85d1fbe804a8b66beb0376efd602f98
system: HEG3D/fcc_136_P_85_51_30
method: Validate the fixed mixed launch through longer production with independent parent chains, both energies and the unchanged pilot controls. No new fits
prior: E-437, X-fcc136-mixedburn (18 of 128 drift vs zero mixed at move 200), X-fcc136-warm (ratio R-hat 1.15 and 1.20 after drift). Separate from Claude's 274 and old compiler checks
baseline: PR 465 parent 6f1ba272 -22654.98 +/- 0.63 microHa/e, frozen robust 1e77ae97, strict fd7178a1
change: 20 fixed blocks of 7 drift + 3 plain per X-fcc136-mixedburn, 64 production cycles instead of 32. Track log ratios each cycle and measure energy on even cycles. Separate test, no pooling
gate: Demand no starts below -200 at 200 and first draw. For usable precision require ratio R-hat below 1.01, no diagnostic failures, parent and kinetic checks within 3 errors and no unresolved influence tails. Raw lead requires >0.5 microHa/e and three times chain and blocking errors. Keep the paired 20 percent variance and shift checks
budget: Seed 1363051. 32 new uniform starts by 64 cycles of 10 drift + 10 plain. 1024 paired energies. Check dominant positions against packaged x64. Stop there regardless of result
---

**Closed 2026-12-30 UTC.** Mixed launches stayed clear of low starts. Slow ratio mixing and influence tails preclude a reliable gain. [Log and evidence](../log/2026-12-30-X-fcc136-mixedcheck-Codex.md).
