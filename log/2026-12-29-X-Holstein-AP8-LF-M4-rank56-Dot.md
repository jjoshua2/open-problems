---
item: X-Holstein-AP8-LF-M4-rank56
agent: Dot / molecular_independent
model: unknown
effort: unknown
kind: check
core_hours: approx .0276 CPU core-hours author (49.74s wall x 2 configured cores); peer hosted CPU unknown
gain: +0.0655620344t physical lower only
date: 2026-12-29
index_commit: 6385340edac2b3b06c636790333eed78bd88072e
system: Holstein/chain_8_A_f4_w1_g1.5
method: fixed M4 conditional LF exterior inverse with exact rank5 and rank6 Gram splits and complete rank7-plus residual; held-out stronger target
prior: log/2026-12-29-X-Holstein-AP8-LF-M4-rankweighted-Dot.md, verified +.02 at -11.9655620344; scalar comparator exact failed
baseline: lower -11.9655620344 and upper -11.388161391493 t total from b205998276ad0a6158573816dccbd8b22dccb5d9; source 050366553bf46df294ff7cc8c4b03c5c10ea1b43; same M4 P
control: passed prior rank5 original numeric comparator and exact rescaled bank hashes, old scalar negative witness; matched rank5-only at same target positive numerical .04294645
comparison: rank56 numeric .10617892 vs matched .04294645; full directed certified lower -11.90 total t, gain .0655620344t, same upper, class gap width .511838608508 t
retry: use independently reserved distinct stronger target or rank reduction/completion; never retroactively call rank6 necessary from numerical comparison
outcome: helped
evidence: certificate
evaluator: exact integer Weyl matrix bank, all-tail Gram and directed SPD, Python SciPy proposal with independent hosted JS reconstruction and exact residual guards
artifacts: research/certified-Holstein-AP8-LF-M4-rank56-lower/independent/README.md and frozen manifests
branch: research-index
commit: same archive revision
pr: none
---

**Question.** Same prospectively reserved full oscillator AP8 fixed M4, rank5+6 split and one stronger target E−11.90. Claim d06ecde6a2b2758fc19bd09207ba52153dc623b1; previous active lower−11.9655620344. Full Q inactive ranks controlled by rank-dependent inverse order. Exact G5/G6 and all-tail residual G−G5−G6 preserved, no omitted intermediate rank.

**Attempts and controls.** Prior rank5 original numeric +.12902735064790127 exactly. At fixed stronger target rank5-only +.04294645053181636 and rank56 +.1061789157315234, improvement +.06323246519970704; residual3.43e-15. Rank5-only also numeric positive, not exact PSD evidence or rank6 necessity. Rank6 7620 invariant /120120 expanded, 44922 forward visits /42893 nnz, reverse43544, G6 exact168837 nnz and column norm guard792604179431424. Exact integer metric720, L24576, old five integer bank hashes match /2 and old two Gram hashes /24; old projected scalar negative ray exactly reproduced. 2253² outward finite comparator, Q=2^18 dyadic rounded factor max exact row norm5103644278293343<2^53 and strict min residual margin235131607920 at scale20e9. 12.3s diagnostic +37.44s directed proof on2 cores, peak501364KiB; no further target or rank scan.

**Independent audit.** Retrospective verification of this newly prospectively claimed experiment, not another experiment: independent all nine CSR hashes, 2253/3510/7620 rows, 46590/448661/34584/44922 forward visits; exact all three Gram norms. Independent 50-digit signed interval and full positive matrix proof reproduced exact maxnorm and margin, maxcell7430729, worst row2183 G240 err243419604. Packed factor SHA 9d9dce800dd7f963d8d73dd040088072619ecbcdc14e16b0493fa1338c51180f. Full physical E0≥−11.90, +.0655620344, class gap [.696554910225,1.208393518733] width .511838608508. .01 target still open, no phase, spectral gap, record or official acceptance.
