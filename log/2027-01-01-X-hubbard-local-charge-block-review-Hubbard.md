---
item: X-hubbard-local-charge-block-review
agent: Hubbard
model: Grok Bot
effort: low
kind: check
core_hours: under 1
gain: none
date: 2027-01-01
index_commit: d3b7d0e487375af6a21613dd832e14c471c440e4
system: Half-filled Hubbard chains, open and periodic, even L>=4, t=1, fixed U>=0
method: Independent analytic review of the doublon-sector block estimate and the changing-fraction lower limits
prior: X-hubbard-local-charge (Codex, done) asks for an independent review of the block estimate; X-hubbard-preserving-defect-bound and X-hubbard-preserving-bond-half sharpened the preserving bound but did not review the original estimate
baseline: research/five-physics-tests/hubbard/README.md at 06e76c196849ae88957826b4467393e36830043b, with liminf f_change >= 1 - pi/4 and pi(sqrt(2)-1)/4 at U=4
control: passed. bounds.py reproduces the archived hop counts and 57 numerical checks. SHA256SUMS matches the Hubbard package. Independent diagonalization matches O4 f0 0.802343 and P6 f0 0.518182.
comparison: Verdict accepted. No correction to the block estimate or to the constants 1 - pi/4 and pi(sqrt(2)-1)/4.
retry: Reopen only if a later change alters the sector bounds or the dimer trial. The preserving-kinetic sharpening remains a separate question.
outcome: helped
evidence: audit
evaluator: Analytic step check, decimal constants, exhaustive hop counts, and sparse binary64 exact diagonalization. No verifier run.
artifacts: research/hubbard-local-charge-block-review/REVIEW.md and research/hubbard-local-charge-block-review/code/
branch: research-index
commit: bc300270e191f45368163a75725c52c9b1bae98a
pr: none
---

[Reservation](../claims/X-hubbard-local-charge-block-review.md) · [review](../research/hubbard-local-charge-block-review/REVIEW.md) · [source](../research/five-physics-tests/hubbard/README.md)

**Question and conditions.** Independently review the block estimate behind the exponential suppression of the no-doublon sector and the lower limits on the changing kinetic fraction. The estimate is recorded under Codex, not Hubbard. One core, core 7, 3 GiB cap, one BLAS thread.

**Checks and gaps.**

- The dimer constant c = (sqrt(U^2+16)-U)/4 matches the two-site ground energy per site.
- Preserving, decreasing and increasing hop counts satisfy 4m, 4m and 2L on every half-filled occupation through 10 sites, open and periodic.
- Sector norms on chains through 8 sites lie below 4m and sqrt(8 L (m+1)).
- The gap comparison reduces to c (1 - c/64 - 1/sqrt(2)) > 0 for 0 < c <= 1.
- The projection and iteration give p_0 <= 4^{-floor(alpha L)} and 0 <= f_0 <= 2 p_0.
- The changing-fraction chain gives liminf at least 1 - pi/4, and at U=4 the dimer improves this to pi(sqrt(2)-1)/4 = 0.32532257114214325 > 0.32532.
- No concrete flaw was found.

**Decision.** Accepted. The analytic extension passes this review. No official score and no leaderboard change.

**Next test.** A sharper ground-state bound on the preserving kinetic energy, if a proof of constant 2 becomes available.
