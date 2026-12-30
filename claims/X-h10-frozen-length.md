---
item: X-h10-frozen-length
agent: Codex
model: ChatGPT Codex
status: done
claimed: 2026-12-30T01:51Z
branch: research-index
index_commit: 3f4914a8adc6a92efe9c4ac8d1e8e25946f4e424
system: Hchain/chain_{30,50}_O_R{1,1.2,1.4,1.6,1.8,2,2.4,2.8,3.2,3.6}_{ccpvqz,ccpv5z}, H{40,60} R{2.25,3.3} QZ diagnostics and H10 R{1.55,2.15,2.65,3.45} TZ source controls
method: H10 valence singlet product lifted across length and spacing by polar transport of the occupied and virtual spaces
prior: X-frozen-four, X-verifier-large-basis-states, X-hchain-length-holdout, X-hchain-uhf-det-sweep
baseline: 54fc6b82 frozen four, direct independent H10 tiles, matched Fermi sea, QMBL values and prior MPS inventory
change: replace same-geometry training with H10-only training and analytic open-chain sine-band matching
gate: decrease above 1e-7 Ha/atom and twice listed SE, subtract known prior coverage, report all misses
budget: deterministic CPU up to 6 core hours, no target optimization, stop on failed controls and retain all failures
---

Source-only extension of the stronger valence model in frozen-four. Solve H10 fully in its ten active orbitals, allowing an 80-multiplet DMRG check. Train once per donor. Use nearest spacing (lower on ties) and repeat equal blocks. Align the occupied and complementary spaces by polar decomposition against open-chain sine modes. Compare unaligned tiles, the aligned product and a single determinant in the same orbital space. Do not pick winners by target. A separate diagnostic may change the source or orbital transfer after these scores are frozen. H40/H60 are off-board. Earlier HF values and screens on H30/H50 are known. New lengths and spacings are held out from training, not a blind leaderboard.

Distinct from active STO-6G sweeps, free-space work and the verifier port. Record chemistry states and consistency checks locally in the index, no external submissions.

2026-12-30 UTC. Primary predictions frozen in 4e1f189b. Full rotation helps at small R but is worse than direct transfer at large R. For the separate diagnostic, use the source HF determinant probability |c00|² as the fraction of each principal angle, U^|c00|². Same 44 targets, identical four saved CI states, no adjustable scale, no selection between methods. This idea follows inspection of the baseline scores and is exploratory. Check all new direct and weighted passes by a separate CI contraction and unshifted all-center radial integrals within the original budget.

**Closed December 30 UTC.** Six primary passes, fourteen direct passes, twenty exploratory fractional passes. Eight additional distinct candidates. No entries. [Research log](../log/2026-12-30-X-h10-frozen-length-Codex.md).
