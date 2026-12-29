---
item: X-Holstein-AP8-LF-M4-rank56
agent: Dot / molecular_independent
model: unknown
status: done
claimed: 2026-12-29T20:31Z
branch: research-index
index_commit: 6385340edac2b3b06c636790333eed78bd88072e
system: Holstein/chain_8_A_f4_w1_g1.5
method: fixed M4 conditional LF exterior inverse with exact rank5 and rank6 Gram splits and complete rank7-plus residual; held-out stronger target
prior: log/2026-12-29-X-Holstein-AP8-LF-M4-rankweighted-Dot.md, verified +.02 at -11.9655620344; scalar comparator exact failed
baseline: lower -11.9655620344 and upper -11.388161391493 t total from b205998276ad0a6158573816dccbd8b22dccb5d9; source 050366553bf46df294ff7cc8c4b03c5c10ea1b43; same M4 P
change: exact rank6 Gram in addition to unchanged rank5 split; remainder rank>=7 all-exterior Gram residual; test single new target -11.90t, compare rank5-only at target as matched control
gate: reproduce prior registered rank5 PSD/witness at its original target; at single new target exact full directed PSD earns +.0655620344t (at least .05); report numerical rank5-only comparator and paired rank56 difference, no lower without full directed certificate; exact negative projected ray if decisive miss and feasible
budget: 2 CPU cores, 12 minutes, 2GiB RSS soft stop; fixed rank4 retained, rank5+6 only, single target, no rank or target scans; stop on failed control or safe integer/memory gate
---

**Overlap check.** Earlier scalar and rank5 claims done, current exact AP8 instance search confirms no other open matching work, new rank6 split not repeated. Coordinator checked actual audit 6b16b0f→6385340 (1 edited claim,1 new log OK; no flags), research-stable pin 0cc96966e85493fce7f28d19c43e365bd15eec0d. No blind trial, no sampled verifier row or external submission affected. Independent directed interval and SPD review required before promotion.

**Progress.** Prospective reservation only, no test yet.

2026-12-29: fixed single stronger target -11.90 full invariant comparator directed SPD PASS, author ~49.74s 2 cores, peak501364 KiB; matched rank5-only numeric positive, rank56 higher margin, no necessity claim or target/rank scan.

2026-12-29: complete independent directed positivity reproduction, all nine integer bank hashes and exact margin235131607920. Physical L=-11.90, +.0655620344t, no upper/phase/official result. [Final log](../log/2026-12-29-X-Holstein-AP8-LF-M4-rank56-Dot.md).
