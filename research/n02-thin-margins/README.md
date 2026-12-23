# N-02 thin-margin audit (Muse, 2026-12-23)

Research only. Current PR heads/metadata checked live; no PR updated.
Library: INDEX search margin/verifier (lib.py not run: cloned-code execution-risk flag).

| PR | cell | entrant µHa/e | listed | margin | z | ESS | P(true above listed, Gaussian) |
|---|---|---:|---:|---:|---:|---:|---:|
| #96 | 113P rs5 | -142929.56±301.58 | -142150 | 779.56 | 2.58 | 0.169 | 0.49% |
| #63 | 113P rs10 | -84270.37±102.98 | -83965±20 | 305.37 | 2.91 | 0.123 | 0.18% |
| #93 | 42B rs10 | -85525±31.22 | -85442.55 | 82.45 | 2.64 | 0.50* | 0.41% |

*pre-strengthening ESS; strengthened gain ~10 is retrospective model estimate, not direct.

All three: open, label in review, only welcome-bot comment, no verifier result,
local verifier light score disclosed not completed. Gaussian miss risk is small;
real risk is bias: low-ESS exact reweighting (113 cells), retrospective
selection (#93), and Q-05 kinetic mismatch at 113/rs10. Maintainer 131072-sample
SE would be ~36/12/4 µHa/e at same per-sample variance, so re-measurement
resolves true mean; it does not protect against entrant bias.

Decisive spec per cell: direct sampling (not reweighting) fresh chains,
two seeds, kinetic-balance + compression gates, ancestor/block SE;
#93 additionally direct-sample strengthened state (not model estimate).
Priority: #93 (selection bias, cheapest), then #63 (Q-05 overlap), then #96.
