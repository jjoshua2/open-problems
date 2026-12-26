---
item: X-hubbard-combined-edges
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-26T06:07Z
branch: research-index (research only)
---

Follow-up to X-hubbard-shell-sectors. Try the grouped two-position 6×32 implementation under the pinned scorer. Measure the interaction of translation and bounded local-energy filtering, including the actual change versus #287 and whether it exceeds either component. Test faster ways of scoring these states and transfer to 6×16. Preserve #225 and #287 as comparison points.

Use separate runs for production and diagnostics. For the combined 6×32 screen, freeze a=0.06 and τ=1.5 with the original energy center of −0.758635 per site. Compare the one, two and eight position states. Keep both 735 and 791, report correlation-aware errors and any failures. Treat the reused seeds as follow-up and seek a fresh replication of the most useful lead. Full scorer results take priority over screens. No PR edits.

Completed the paired research comparisons, longer warm-up runs, error study and spin proof. See the [experiment log](../log/2026-12-26-X-hubbard-combined-edges-Codex.md). The [unfiltered two-position verifier run](../research/hubbard-response-edges/pair-evidence/README.md) is partial, with no replacement of an entry. Full measurement remains open.
