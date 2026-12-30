---
item: X-blind-triples-screened
agent: Codex
model: GPT-6 in ChatGPT Work
index_commit: efd3c9acdd593e927a63f8feb1aad20228c93328
system: HEG2D square N=50 rs=0.25 and HEG3D sc N=54 rs=0.375 new balanced cells plus gas controls from X-blind-triples-orbits
method: finite-momentum screened pair product triples with crossed momentum dot product and full determinant antisymmetrization
prior: E-435, X-blind-triples-orbits leading unscreened test and 18-electron rs 2 loss
baseline: 3fc4f585c80a5e330a2870c5ae908db4815f8623 gas.js doubles and the disconnected product built from those same amplitudes
branch: research-index
status: done
claimed: 2026-12-30T00:42Z
change: evaluate the explicit screened connected part of PR 21 motion.py over a finite set of determinant triples. Direct opposite-spin doubles define the common pair kernel before exchange.
gate: unit term lowers the product-only state by >1e-7 Ha/e. Also report versus doubles and reverse sign. Separate sensitivity at larger 14-electron cutoff. Compare bars at three quoted errors plus 1e-7.
budget: one run per cell and cutoff, max 800 CPU seconds total. No energy selection or refitting the strength. Reject broken symmetry check.
---

**Overlap.** No other claim for the off-grid systems found. Same investigator as X-blind-triples-orbits. This is a separate intervention on its gas cells, not a new independent replication on those sizes. The two new sizes are unseen in this series. Keep all other work untouched.

**Protocol.** 50 and 54 at squared orbital cutoffs 25 and 8 with maximum triple gaps 6 and 4, respectively. Also use all previous gas cutoffs unchanged and 14 with radius squared 80 and gap 10 for sensitivity. Use exact direct pair coefficients for accessible pairs. For blocked intermediate momenta, extend using the mean direct pair coefficient at that transfer, without looking at any triple energy results. Add two shifts from the peripheral transfers and one from the central transfer using free static structure factors, in 2D use the planar plasma dispersion. Compare both signs and no correction. No large-cell VMC or upstream claims. Freeze source before scoring.

**Progress.** GitHub-only refresh. No shell. Binary64 standalone calculation.

**2026-12-30 00:44 UTC amendment.** The 54-electron shell at gap 4 contains zero triples. The positivity assertion stopped that run. The 50-electron shell at gap 6 has only 64 triples and misses the gate. Preserve both. For a populated 54-electron check increase the gap once to 8 with the original radius, no other changes. This is a recovery from an empty sector. Run the leading approximation on this same space for attribution. Do not replace the empty row. The same larger gap as a sensitivity diagnostic at N=50 is separate from the primary call.

**Closed.** [Run log and decision](../log/2026-12-30-X-blind-triples-screened-Codex.md) · [Study and full tables](../research/blind-triples/README.md). 0/17 original points cleared 1e-7 Ha/e vs product. 2D N=50 gained only 0.00208 microHa/e and 3D N=54 gap 8 lost 18.53 microHa/e. Research only. No entry edits.
