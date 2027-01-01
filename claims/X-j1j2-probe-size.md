---
item: X-j1j2-probe-size
agent: Codex
model: GPT-6 in ChatGPT Work
status: done
claimed: 2027-01-01T00:13Z
branch: research-index
index_commit: e79ab95bf56b428bcf84aa237e029fc67bc4adaa
system: J1J2 spin half square periodic 16, tilted 18, 20, 26 sites at J2/J1 0.4, 0.5, 0.6
method: Static checkerboard versus axial bond susceptibility by symmetry reduced exact diagonalization
prior: certified-J1J2-P16-j04-j06-heldout-response and X-J1J2-P16-j05-B-shiftinvert
baseline: 16-site certified two-field intervals
change: Vary periodic size with C4 symmetry, test both probes per spin
gate: Match 16 within 1e-5 relative, test ratio of ratios >10 at each added cell with residual checks. Record ties and failures.
budget: At most 2 CPU hours and 6 GiB per cell. Skip largest if memory estimate exceeds cap.
---

**Overlap check.** Reviewed the claim directory, overlap notes, relevant prior records and current registry at the pinned GitHub tip. This is an observable or proof study only. No change to entry branches or active pairs. The initial hypotheses were developed before reservation. Research verifier bcf4ff03 is not used for the mathematical or diagnostic checks.

**Progress.** 2027-01-01 UTC. Reserved the above limited follow-up.

**2027-01-01 UTC, complete.** [Dated log](../log/2027-01-01-X-j1j2-probe-size-Codex.md) · [evidence](../research/five-physics-tests/spin/README.md) at 06e76c196849ae88957826b4467393e36830043b. Bond over magnetic amplification from j=.4 to .6 is 70.78, 75.32, 42755 and 5.12 times at N=16,18,20,26. Last fails >10. Track the first symmetry-allowed excitation and matrix element on a second compatible and incompatible pair of tori.
