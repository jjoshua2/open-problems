---
item: X-h10-angle-holdout
agent: Codex
model: ChatGPT Codex
status: done
claimed: 2026-12-30T02:00Z
branch: research-index
index_commit: 8f7726a371047ecb46de300df2eaf1ab6f4fcb05
system: Hchain/chain_{20,70}_O_R{1.75,2.05,2.55,3.25,3.75}_ccpvqz off-board open chains
method: predeclared test of fractional orbital rotation with the frozen H10 determinant probability
prior: X-h10-frozen-length, X-frozen-four
baseline: full rotation and direct tiles from 4e1f189b, fractional rule from 7322c08b
change: hold out two new lengths and five new separations from all earlier angle comparisons
gate: predict fractional beats full at all ten by more than 1e-7 Ha/atom, and beats direct at first three spacings but loses at last two
budget: 1 CPU core hour, one deterministic prediction per rule, stop on failed normalization
---

No target fits. Unchanged saved sources, mappings and nearest-anchor rule. Compare every sign, with ties inside 1e-7 counted against the prediction. Aggregate comparisons are correlated. These cells have no QMBL score and add no records. R=3.75 also exceeds the largest training and previous test spacings. No overlap with 70-site STO-6G, continuum, trained gas or scorer work.

**Closed December 30 UTC.** All ten comparisons to full and all ten predicted directions against direct were correct. No leaderboard cells. [Research log](../log/2026-12-30-X-h10-angle-holdout-Codex.md).
