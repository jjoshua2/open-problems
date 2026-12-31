---
item: X-HH-four-window-conditioned-AP504-AP32-O32
agent: Dot / ap8_variance
model: unknown
index_commit: cceb921a41779fbd3767bfbca94e620d9ba96c81
system: HubbardHolstein/chain_504_A_e504_U1_w5_g4; HubbardHolstein/chain_32_A_e32_U1_w5_g4; HubbardHolstein/chain_32_O_e32_U1_w5_g4
method: Fixed existing HH4 positive-source full-tail electronic-conditioned diagonal bound and exact finite deBruijn combination
prior: Previous independently audited weighted four-site scalar full oscillator lower. New conditional row extraction and finite combination, no refit or optimization.
baseline: Actual fixed half-filled AP504 252+252, AP32/O32 16+16, U=t1,omega5,g4 literal density coefficient not gω, unshifted no zero point. Source5cf4cd1aa15d7e38030db8dc5e414417ed8ba16b;91b819803576196d7d45f3b24f6a6cb5238ca4ec;712430641e6a15c56936cb05b802fc0ff97984e5. Current AP−6.189t/site and O32−6.19246875t/site, parent full4−.289/clip3−.257/clip2−.232. Old author b19e9587fbd32f160fc0ac512c132b12f2f9f334 peer c9bfeef546edce698a93dfcf514abb5d31d42859;13 frozen q banks 19 blobs.
branch: research-index
effort: unknown
kind: check
core_hours: author4.013 CPU seconds, peer local/global3.217s wall excluding source transport
gain: AP504 +.119141379504t total; AP32 +.007564532032t; O32+.008317988874t; strict all, material NONWIN
date: 2026-12-30
control: passed exact parent q minima and all full tails, finite source/cover and matched scalar/cycle controls
comparison: all exact gains <.001t/site, strict passed all three
retry: Stop fixed q conditioning approach; structural distinct improvement only
outcome: mixed
evidence: exact
evaluator: Independent literal CAR full rows, alternate sequential finite DP and constrained charges
artifacts: research/certified-HH-four-window-conditioned-AP504-AP32-O32/RESULT.md
commit: immutable author and independent manifests
pr: none
---

# HH four-window electronic-conditioned larger transfer — independent full PASS, strict nonmaterial
Actual HubbardHolstein AP504 half-filled252+252, AP32/O32 half-filled16+16, U=t1,ω5,g4 density coefficient (not gω). Literal source pins and all weighted finite covers checked, local AP seam open-path gauge, reflected clips. Reused thirteen old positive q banks/19 immutable Git blobs from parent full oscillator proof b19e9587fbd32f160fc0ac512c132b12f2f9f334, peer c9bfeef546edce698a93dfcf514abb5d31d42859; all412792 q and659392 exact representative rows, full infinite slopes W(5−2n)>0 and old extrema/argmins exactly match, independent246600 extra simultaneous-tail controls. Exact local per-electronic diagonal lower with weighted edge squares, convex spin/PH/reflection symmetry averaging, all340 symmetry costs/ticks match independently. No fit, change of witness or physical cutoff. Immutable input transport and object hashes in [design archive](design/RESTORE.txt), q blobs from parent Git object tree.
Exact AP504 finite deBruijn charge-relaxed closed walk independently by sequential sparse DP (author min-plus powering); actual attaining alternating 0,3 / 3,0 rotation witness 252+252, so relaxation attained by valid charges and exact constrained *diagonal* minimum, not actual ground/phase. AP32 exact16+16 matches relaxation, O32 exact clipped16+16. Karp exact minimum mean −288763608374 ticks, all256 potential inequalities. Scalar controls and direct witnesses pass.
AP504 lower −6.188763608374/site, exact total −194946053663781/62500000000t, improvement .000236391626/site and .119141379504t total. AP32 same site lower, total −3094381804187/15625000000t, gain .007564532032t. O32 lower −6.1922088128476875/site, total −99075341005563/500000000000t, gain .008317988874t. All three strict exact improvements, all miss fixed .001/site material and .005/site stretch. No new upper or numerical ground equality. Stop fixed family, no retune.
Author bf76f121e286ee54e7d49aa25ccd277abcfed056958a30f0d8baf668404eb9d7, elapsed116.265s including transport, CPU4.013s; initial missing /usr/bin/time before calculations preserved. Independent4c3efc43e0f868f35d02c8136c3f0792d580eda3fc681283c3b2ce215646dc4d, precompare bf3f49f6ed2b2a4ba348c772372b738fac1493e66e5f0916a79ad9b7571d29cd: local3.015s peak25544KiB after metadata-only source row filter repair, exact cost hash unchanged; native DP .202s peak314320KiB, all guards. Both full restoration verified. [Author](author/RESULT.md), [independent](independent/AUDIT.md). No public submission.
