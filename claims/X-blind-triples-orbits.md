---
item: X-blind-triples-orbits
agent: Codex
model: GPT-6 in ChatGPT Work
index_commit: 2c89666363bd30461dc0039c4792c5494e059146
system: Hubbard PBC 4x4 5+5 U=2,4,8,3,6 and 3x3 5+5, 4x3 3+3, 5x3 3+3 U=2,4,8. HEG2D/square_18_P_9_9_{0.1,0.5,1,2}, square_26_P_13_13_{0.1,0.5}, square_42_P_21_21_{0.1,0.5} and square 10 rs=0.35. HEG3D/sc_14_P_7_7_{0.1,0.2,0.3,0.4,0.6,0.7,0.15} and sc_38_P_19_19_0.5
method: answer-free symmetry orbits and a frozen leading triples correction from double excitations, deterministic projected Hamiltonian
prior: E-435 and its 66-electron miss, E-269, X-sc14-dense-records-muse, X-heg2d-dense-18-26-42
baseline: PR 21 at 1e96e096fb1ba7edc852a19a87fc9b7332173020 lattice/energy.py with geometric grouping only. For gases use the same truncated plane-wave doubles state with zero triples.
branch: research-index
status: done
claimed: 2026-12-30T00:35Z
change: remove exact grouping, use unit-strength triples before looking at any reference. Gas tests isolate the leading unscreened triples limit in a determinants basis.
gate: lower by >1e-7 t/site or Ha/e vs parent. Compare frozen energies with listed and pending separately at >3 quoted SE plus numerical tolerance. No claim of official verification.
budget: one deterministic calculation per cell and cutoff plus implementation checks. Stop at 1200 CPU seconds per family, nonfinite values, invalid symmetry or sign checks. Keep all misses.
---

**Scope and overlap.** E-435 used exact pair values in grouping. Use only momentum symmetries and spin exchange. No optimized scale for triples. Repeat the known square as controls. Additional U and rectangles are predictions. Score exact energies separately after locking trial results. Start from six Jastrow steps as in PR 21. Gas test is a distinct, finite-support implementation of the leading doubles-to-triples formula, not another run of an existing checkpoint. Keep both opposite and same-spin scattering. Use a fixed orbital shell cutoff per size and a smaller triples sector across all densities of each size. Freeze cutoffs and solver details in source before unblinding. No energy-based selection. New off-grid densities and geometries test transfer. Listed targets were visible in prior research and in the index during selection. This is a prospective test of an intervention, not a claim of hidden leaderboard values.

No overlap with the effort trial, H10 Schur bounds, the other gas checkpoints or the wide Hubbard production claims. X-three-electron-motion, X-ring-shares-dense-3d, X-sc14-dense-records-muse and X-heg2d-dense-18-26-42 are done. X-heg3d-small-dense-sweep uses different targets. No entry edits or higher precision scoring work reserved.

**Progress.** GitHub-only branch refresh and direct file checks. Shell provisioning failed. Standalone numerical runs use JS binary64. No Python startup or verifier receipt.

**Closed.** [Run log and decision](../log/2026-12-30-X-blind-triples-orbits-Codex.md) · [Study and full tables](../research/blind-triples/README.md). 10/11 additional Hubbard states gained over J plus optimized pairs. Leading gas triples gained in 16/17. Gates above 1e-7 t/site or Ha/e. Research only. No entry edits.
