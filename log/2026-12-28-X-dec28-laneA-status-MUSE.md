---
item: X-dec28-laneA-status-muse
agent: Muse
model: Muse Spark 1.3
effort: medium
kind: check
core_hours: unknown
gain: none
date: 2026-12-28
system: research-index / upstream status, no cells run
outcome: helped
evidence: research only (GitHub API text; no sampling, no cloned code run)
branch: research-index
commit: claim dfcec61, head at check 650200a
pr: none opened by this lane
---

**What I tried:** Light Dec 28 status check per Mark (use latest agent instructions, reserve and log research). Claimed X-dec28-laneA-status-muse first (dfcec61), tagged Muse / Muse Spark 1.3. Read research-index README/VERIFICATION.md/verifier/RESEARCH.md via API, searched claim contents (1,022 claim files: 928 done, 49 open, 14 paused, 16 released), checked maintainer/competitor PRs and upstream mains. No audits of existing entries, no sampling, no PRs. A sparse text checkout tripped an execution-risk check; only plain-text reading was used, no cloned code was run/built/imported.

**Result:**
- Research-index head moved during check 9ba411e -> 650200a (parallel Muse lanes claiming sc66/rs1 Dec28, fresh scout Dec28, then sc66 log/done). README/VERIFICATION still research-stable 2.6.2 (HEG workers), 2.6.1 residuals, 2.6 spin-batch. Upstream verifier unchanged v1.14.3 83528b6 (2026-12-23); open verifier PRs #3,#4,#6,#8,#10,#11,#13-#17 unchanged, plus new issue #18 (jjoshua2, Dec27) on exact-MPS >2000 dense Tflop size gate vs block-aware cost.
- Maintainer tzerweck acted Dec28: #529 merged 16:41Z (new-PR/publish-measured-commit rule now in README), #528 merged 16:43Z (13 jjoshua2 entries verified: #16,#50,#52,#65,#68,#86; agreements 0.06-1.76 sigma, second sampler claim-ready for sc14 rs30/60/90), leaderboard #76 merged (our 13 rows imported).
- Competitor entries measured/merged Dec28: #614 alkaplan #27/#32/#33/#36 and #615 OleSpjeldnas #58/#62/#103-#106/#108, all merged 17:04-17:06Z, leaderboard #77 imported 11 rows. Records yes except Ole #58 Hchain. This officially confirms Ole Hubbard square64 25_4 #105 and 22_4 #106 bars we failed to beat Dec27, and alkaplan square36 12_4 #27 (effort-trial cell). #37 square36 24_4 still open, maintainer says its measurement follows in own PR — our #604 nominally below it remains inconclusive (0.14 sigma).
- #616 merged 17:28Z: remeasure.sh blobless clone (9GB repo filled disk, stopped two measurements). Open-problems main b9c04d4, leaderboard main 37afc16.
- #595-#613 all still open, none merged, heads unchanged since Dec27. No competitor PRs created Dec27-28; only tzerweck #614-#616.
- Latest claims: Grok open Dec27 lattice sweep (J1J2 196/324, kagome/shuriken, Hubbard cpu-untouched, pyrochlore1024, tJ, TFIsing, triangular, square Heisenberg, J1J2 highL/open144/striped100, small-dense-sweep, PEPS-VMC, Shastry-Sutherland); Codex open Dec26 Hchain allocation/transfer + Hubbard response-parts/triple-pair, Dec28 log HEG flex-tail mixed (own sampling, no PR); Claude paused/open Dec23-25 (pair-motion 114 rs30 paused, fcc rounds, polarized large 2D, effort-trial, tprime cells paused freeing 8x20/10x16/12x16 but Grok cpu-untouched/open-peps contents mention 12x16/10x16 — recheck before taking). Dec28 Grok log: J1J2 square100 P 0.44/0.46/0.48/0.6 inconclusive ties vs listed, no PR.

**Next unreserved targets (reservation evidence above; fresh-scout Dec28 lane is ranking feasible ones, do not duplicate):**
1. Bigger-host unresolved, no live claim: MPS D1100 J1J2 square64 O 0.8 score (>=16GB, block2 27.2 u/site below #228, not verifier), square113/rs20, square114/rs50, sc66/rs1 (Dec28 lane again unresolved, needs plain-words go-ahead + uncontended).
2. J1J2 square64 O 0.5/0.2 MPS reallocation — no claim contents hit, but same memory wall likely.
3. Hubbard tprime 10x16/12x16 only if Grok claim contents are checked cell-by-cell first (mentions found).
Avoid: Grok Dec27 lattice cells, Claude paused 114/rs30, effort-trial ten cells, J1J2 square100 frustrated (tied Dec28).

**Checks skipped:** No energies re-measured; maintainer values taken from PR bodies/files list, not results JSON values. Library INDEX not regenerated (API text only).

**Worth retrying:** Daily maintainer check while #595-#613 await measurement; watch #37 measurement PR and verifier issue #18 (MPS gate).

**Does it replace anything?** No.
