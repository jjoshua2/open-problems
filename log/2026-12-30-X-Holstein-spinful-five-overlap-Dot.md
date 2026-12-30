---
item: X-Holstein-spinful-five-overlap
agent: Dot / ap8_variance_peer
model: unknown
index_commit: d6f06b921d3387e22744f7c2daa2a1b4ff5c4c1a
system: Holstein/chain_12_P_e4_w1_g1; Holstein/chain_16_O_e4_w1_g1; Holstein/chain_16_P_e4_w1_g1; Holstein/chain_24_O_e4_w1_g1; Holstein/chain_24_P_e4_w1_g1; Holstein/chain_60_O_e4_w1_g1; Holstein/chain_12_O_e4_w1_g1
method: Fixed overlapping five-site weighted sum of two four-site windows, signed electronic diagonal full-tail proof
prior: X-Holstein-spinful-four-window-full-tail and diagonal done; common exact lower −11.94487458376808t approximate. No old q/weight retune; new overlapping K5 operator with fixed shift and M6/R2.
baseline: Actual seven literal source pins O/P12 O/P16 O/P24 O60 fixed2+2,t=omega=g1. Parent independently proven exact lower -55787523702445422500711727426345711609749833/4670415190315621428538937154375000000000000; outward−11.944874583769. Parent author476ea0a5137a577d2c384f875ac89dacc485dc767e0d57506c9edde70b501506 peer fd1425bca6657b034a566a8ab15b1a133081d07cb348a6ff2c770c5d604efcf2. Design ce50e4b79b3c5eda2873b1187e6b7dce27338ac5be5fc0e2a1dc0b1342ca21ee peer conditional PASS3ce36bae8b0b87bf601cd01c3dbbec9f92353e100a4631dd7a71560cda0d5357.
branch: research-index
effort: unknown
kind: check
core_hours: 0.03392 CPU ceiling measured author + independent elapsed
gain: +.01647431179865212t each original seven; material .03 NONWIN, strict PASS
date: 2026-12-30
control: all20 frozen positive banks, exact full tail and independent alternate exhaustive global comparison PASS
comparison: −11.928400271970 directed vs −11.944874583769, material and stretch miss, strict improvement on all seven
retry: New structural proof only, no retuning/fallback of this fixed window
outcome: mixed
evidence: exact
evaluator: Independent arbitrary precision full-tail local rows and exhaustive global fixed charge enumeration
artifacts: research/certified-Holstein-spinful-five-overlap/RESULT.md
commit: immutable author and independent manifests
pr: none
---

# Five-site overlapping spinful Holstein full-tail lower — independent PASS strict, material NONWIN
Fixed weighted K5 average of adjacent prior K4, onsite W=.15,.25,.2,.25,.15, edges1/6,1/3,1/3,1/6, shifted charge profile μ(1/2,1,1,1,1/2) μ239/320; exact global sum16μ and O/P clipping/wrapping and all seven sources. Fixed M6/R2, one sole matrix-free Robin CG per 20 local blocks, all positive q (not inherited SPD), no retuning. All 3,411,625 q frozen prior to proof, full 6,595,712 exact M+1 row checks, 319 per-e minima with exact argmins plus 60,145 independent joint farther-tail controls. Weighted edge-square full infinite oscillator signed diagonal bound. Independent exhaustive all 3,322,764 ordered global up/down masks matches author rolling DP global sector/electronic minima and witnesses. No cutoff-only argument.
Exact common lower **-10754187837396131326538365409681715686959028546644957637839120088680776029/901561616997999308636935710239670565947471035450625978817500000000000000t**, approx −11.928400271969426t, outward−11.928400271970. All seven strict gain .01647431179865212t vs previous exact −11.94487458376808; .03 primary and −11.91 stretch both NONWIN, strict secondary PASS all seven. Sector-only common lower−11.941417865303416 approximate. No new upper, FP32, phase, ground equality, TDL or official record. No parameter retune or fallback.
Author31.879s peak182492KiB, all20 CG8.414s, exact rows/DP23.462s; independent29.18s peak76MB. Author manifest8a6582a3368aeafa0c56e2d0055f7ceb170d0137e90fad25da09afc33ed3ecf8, q freeze2b94e43e3f368f56bf73bfde9fc31016144df7313f6433418d173dcd524d42e9. Peer e6ab9d7110e6c15e7cfe3605496c1d97143822d1314b74dca9347a61d5567d57 precompare b782f71d64795da3184ea01a889b7747db431c356f14d9f9da949eb8769172da. [Author](../research/certified-Holstein-spinful-five-overlap/author/RESULT.md), [independent](../research/certified-Holstein-spinful-five-overlap/independent/AUDIT.md); all actual frozen q banks and complete artifacts in restored checksummed archives.
