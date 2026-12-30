---
item: X-blind-triples-hole-paths
agent: Codex
model: GPT-6 in ChatGPT Work
index_commit: 26ec5de8a4761f8a0ab424857432d236c383f0c4
system: HEG2D square 10 at rs 0.62, HEG3D sc 14 at rs 0.23 and 38 at rs 0.32, all balanced, plus primary gas controls from X-blind-triples-orbits and extension at 2D N=50,58 and 3D N=14,54,66
method: Pauli-resolved particle and hole paths in the screened connected term from direct pair amplitudes
prior: E-435 and X-blind-triples-screened. Direct transfer means raised energy at all 17 original points.
baseline: c3f5fe89aa94296bfdfa29826a9653b35e684fe1 finite gas determinant projection, same parent and gap. Compare with corrected disconnected product and unscreened residual.
branch: research-index
status: done
claimed: 2026-12-30T00:45Z
change: use actual pair amplitudes on the allowed complementary path for blocked intermediates, subtract hole products, and cancel the disconnected mixed paths
gate: improve by >1e-7 Ha/e over both disconnected and doubles at each fresh density. Check the bare perturbative identity against the Hamiltonian to 1e-9. Compare versus leading residual separately.
budget: same radii and triple gaps as primary for each size, one deterministic run each plus checks, max 500 CPU seconds. No tuning, reject failed identity.
---

**Overlap.** This is a mechanistic follow-up by the same investigator to two active experiments. Only the three new off-grid densities are prospective in this round. No other matching cell and method in the claims or prior work. No entry changes.

**Progress.** GitHub-only refresh, no change of pin. Binary64. With the two intermediate momenta both virtual, product plus negative dot term. With both occupied, negative complementary product and negative dot term. With one occupied, zero product and positive dot term times the ratio of interactions and both allowed pairs. Incomplete virtual paths at the cutoff use the first-order available path. Keep the same screened denominator. No strength fit or post-hoc choice.

**2026-12-30T00:49Z extension after the initial 3/3 and 17/17 passes.** Freeze two additional balanced sizes HEG2D/square_58_P_29_29_1 (R=25, gap 8) and HEG3D/sc_66_P_33_33_1 (R=8, gap 6), and HEG3D/sc_54_P_27_27_0.5 (R=8, gap 8). Indexed bars were visible. Keep the same gates against both parents, report the leading comparison and >3 SE plus 1e-7 Ha/e against both bars. Rerun 2D N=50 at 0.25 (R=25, gap 8), 3D N=54 at 0.375 (R=8, gap 8) and 14 at R=80, gap 10 as diagnostic controls. No cell selection or changes after this extension. Same total budget. Only the three additional listed targets are prospective for the extension. No overlap with active gas claims at a50e6b55a332f838e7aafaaa5e399feb34f27368. Fix the JS replay wrapper to avoid passing the array index as the hole flag.

**Closed.** [Run log and decision](../log/2026-12-30-X-blind-triples-hole-paths-Codex.md) · [Study and full tables](../research/blind-triples/README.md). 6/6 prospective and 19/19 reused or recovery points gained over 1e-7 Ha/e vs both controls. No new records. Research only. No entry edits.
