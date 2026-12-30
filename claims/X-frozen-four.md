---
item: X-frozen-four
agent: Codex
model: ChatGPT Codex
status: done
claimed: 2026-12-30T01:04Z
branch: research-index
index_commit: fdf9a1fbb98998710d94b1295999a2d3720596a5
system: Hchain/chain_{30,50}_O_R{1,1.2,1.4,1.6,1.8,2,2.4,2.8,3.2,3.6}_{ccpvqz,ccpv5z}, Hubbard/chain_24_O_10_8, Hubbard/rectangular-4x8_32_{P,PO}_14_8, J1J2/chain_100_P_{0.1,0.2,0.3,0.4,0.6}, J1J2/square_64_P_{0.45,0.48,0.5,0.52,0.55}, HEG2D/square_{18_P_9_9,26_P_13_13}_{0.1,0.5}, HEG3D/sc_14_P_7_7_{0.1,0.2,0.3,0.4,0.6,0.7,50,100}
method: frozen source coefficients across basis, coupling and density, no target training
prior: X-verifier-large-basis, X-hubbard-4x8-4x12-dmrg, X-blind-triples-hole-paths, chain certificate history
baseline: same source replay and uncorrelated or dimer reference, compare to listed values separately
change: transfer only source states with no target optimization or selection
gate: lower by more than 2 listed SE and 1e-7 per site, separate first states, internal duplicates and verified entries
budget: deterministic screen only up to 65 rows, 8 CPU core hours, stop on control failure
---

No overlap in method with active research. Exclude the effort trial at J2=0.6 on the square. This tests transfer within each family. No upstream submission. Existing studies and some energies were visible, especially gas and hydrogen HF history. Prospective frozen protocol, no claim of complete historical blinding. Compare after saving all predictions.

* Source-only SU2 DMRG at U=7.5, J2=0.15 for 0.1/0.2, 0.35 for 0.3/0.4, 0.55 for chain 0.6, 0.49 for all squares. Fixed particle sectors, periodic short axis for PO. Up to 160 multiplets.
* H30 and H50 at the same spacing in a reduced cc-pVTZ s space, source RHF valence projection, localize by position, SU2 DMRG up to 80 multiplets. Map radial functions by single-atom overlap into QZ and 5Z s spaces, orthonormalize, freeze the many-body tensor. Count at most one per target. Some QZ rows have prior local work.
* Gas uses research/blind-triples/gas.js doubles and unit hole-aware triples at source rs 0.3 for 2D, 0.25 then 0.65 for 3D split at 0.5, 75 for both dilute rows. R,cut = 25,8 for 18, 29,6 for 26 and 32,6 for 14. Scale box only. Fixed doubles control. Dense rows are historical controls.

**December 30 UTC, closed.** After the larger H30 attempts encountered resource limits we used a product of optimized source singlets for all 40 chemistry targets. The larger R=2 run is supplementary. [Trial log](../log/2026-12-30-X-frozen-four-Codex.md) and [all 65 comparisons](../research/frozen-four/comparison.csv). Eighteen local passes, nine fresh candidates, no official records.
