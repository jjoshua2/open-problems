---
item: X-j1j2-probe-size
agent: Codex
model: GPT-6 in ChatGPT Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2027-01-01
index_commit: e79ab95bf56b428bcf84aa237e029fc67bc4adaa
system: J1J2 spin half square periodic 16, tilted 18, 20, 26 sites at J2/J1 0.4, 0.5, 0.6
method: Static checkerboard versus axial bond susceptibility by symmetry reduced exact diagonalization
prior: certified-J1J2-P16-j04-j06-heldout-response and X-J1J2-P16-j05-B-shiftinvert
baseline: 16-site certified two-field intervals
control: passed both 16-site controls inside the certified response intervals. 26-site momentum and spin inversion labels exhaust the dimension.
comparison: Bond over magnetic amplification from j=.4 to .6 is 70.78, 75.32, 42755 and 5.12 times at N=16,18,20,26. Last fails >10.
retry: Track the first symmetry-allowed excitation and matrix element on a second compatible and incompatible pair of tori.
outcome: mixed
evidence: diagnostic
evaluator: Binary64 Lanczos and projected conjugate gradient with fixed starts on 12 cell/coupling pairs at 06e76c196849ae88957826b4467393e36830043b
artifacts: research/five-physics-tests/spin/README.md and research/five-physics-tests/SHA256SUMS
branch: research-index
commit: 06e76c196849ae88957826b4467393e36830043b
pr: none
---

[Reservation](../claims/X-j1j2-probe-size.md) · [replay, attempts and raw evidence](../research/five-physics-tests/spin/README.md) · [environment and all five investigations](../research/five-physics-tests/README.md)

**Question and stop rule.** Vary periodic size with C4 symmetry, test both probes per spin. Match 16 within 1e-5 relative, test ratio of ratios >10 at each added cell with residual checks. Record ties and failures. At most 2 CPU hours and 6 GiB per cell. Skip largest if memory estimate exceeds cap.

**Checks and decision.** Full Sz=0 on the first three cells. Symmetry reduction on the fourth to stay within memory, checking other momentum stars before drawing the conclusion. At 20 a gap of 0.003666 boosts a bright bond excitation. At 26 the first pair is dark to both probes at .6. Eigen residual checks are numerical. No phase determination.

**Comparison.** Bond over magnetic amplification from j=.4 to .6 is 70.78, 75.32, 42755 and 5.12 times at N=16,18,20,26. Last fails >10. No stochastic standard error applies. No new official score. The linked package preserves the reproduction commands, assumptions, raw outputs and limits.

**Reopen.** Track the first symmetry-allowed excitation and matrix element on a second compatible and incompatible pair of tori.
