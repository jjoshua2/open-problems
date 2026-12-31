---
item: X-heg-sharedC128
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: 0.66
gain: none
date: 2026-12-31
index_commit: 7b8b9789392a629b2cc7ff7566f3d1737ae6b501
system: HEG2D polarized triangular research torus N128 rs33 twists 10 and 11
method: Short direct crystal check at both twists using the fixed shared angular update
prior: X-heg-shared128, X-heg-share33, X-heg-twist33, X-heg-dilation33, Q-06, E-431, F-011
baseline: Local C −29221.104 ± .112 µHa/e at 19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4. Two fixed-path Shared over Local estimates .0232 ± .0067 and .0229 ± .0037.
control: Signed endpoints and propagation checks passed. Short controls have mixing warnings. C11 production time shifts in T, V and B and a Bragg start difference persist under chain deletions.
comparison: Direct shared C −29220.539 ± .499 µHa/e. Independent raw saving −.565 ± .511, paired raw −.0303 ± .0507 and paired price +.0165 ± .0138. Fresh G minus C −.760 ± .559. Both three-error decisions unresolved.
retry: Equal 4096-step production in both phases, three new independent batches, verify C11 halves and start order. No pooling with old draws.
outcome: inconclusive
evidence: own sampling
evaluator: Native float64 signed guided projection. freshC.py committed at 1adb95a9e608e5ef4a32de6b024a0c75a20e0c8c after launch from worktree base 1634d424aa313d4890d9e331ab5c2cb05849533e. Source hashes on cards. No QMBL row.
artifacts: https://github.com/jjoshua2/open-problems/blob/b3dec7d020772a2b74bc420965b907f93b491108/research/heg-periodic-fields/dilation33/shortC.md
branch: codex/heg-dilation33
commit: b3dec7d020772a2b74bc420965b907f93b491108
pr: none
---

**Question.** Does new signed sampling confirm the fixed shared correction and resolve the direct fluid minus crystal gap? No fit. Same phase-specific locked coefficient files from 5f522603e0a9ae04d8608505231cb0bd489c65c2. The [G result](https://github.com/jjoshua2/open-problems/blob/b3dec7d020772a2b74bc420965b907f93b491108/research/heg-periodic-fields/dilation33/fresh.md) was known before this separate C check. Launch research-index c4d9e684f71dda74c05abd2ff46a91f67613dfcf. Eight chains per twist, four uniform and four ordered, 96 initialization moves, seven leapfrog steps plus a plain proposal per cycle. CPU 16,18,20,26 nice 19, no GPU. Peak 145852 KiB, about 755 s including controls and split audit.

| Trial | Seed / shift, burn | Requested / completed | µHa/e | Checks | Card |
|---|---|---|---|---|---|
| C10 control | 95400110 / 95700110, 128 | 256 / 256 | excluded | Lag and split R-hat, kinetic stencil <.00149 | [test](https://github.com/jjoshua2/open-problems/blob/b3dec7d020772a2b74bc420965b907f93b491108/research/heg-periodic-fields/dilation33/data/directC10test.json) |
| C11 control | 95400111 / 95700111, 128 | 256 / 256 | excluded | Lag, split R-hat and influence, stencil <.00134 | [test](https://github.com/jjoshua2/open-problems/blob/b3dec7d020772a2b74bc420965b907f93b491108/research/heg-periodic-fields/dilation33/data/directC11test.json) |
| C10 | 94400110 / 94700110, 4096 | 8192 / 8192 | −29221.368 ± .796 | +.0054 ± .0236 price saving, no flags, 343 s | [10](https://github.com/jjoshua2/open-problems/blob/b3dec7d020772a2b74bc420965b907f93b491108/research/heg-periodic-fields/dilation33/data/directC10.json) |
| C11 | 94400111 / 94700111, 4096 | 8192 / 8192 | −29219.710 ± .603 | +.0277 ± .0142, T V B time and Bragg start warnings, 367 s | [11](https://github.com/jjoshua2/open-problems/blob/b3dec7d020772a2b74bc420965b907f93b491108/research/heg-periodic-fields/dilation33/data/directC11.json) |

**Decision.** [Joint result](https://github.com/jjoshua2/open-problems/blob/b3dec7d020772a2b74bc420965b907f93b491108/research/heg-periodic-fields/dilation33/data/directC.json). The correction passes .01 but only reaches 1.20 chain errors. No win or phase decision. The C11 kinetic and potential shifts partially cancel. The [split sums](https://github.com/jjoshua2/open-problems/blob/b3dec7d020772a2b74bc420965b907f93b491108/research/heg-periodic-fields/dilation33/data/directC11split.json) show a kinetic balance shift between −59.51 and −40.63 µHa/e under every single deletion. Distinct order survives but start dependence requires a longer check. All 8192 C and 32768 G points per twist enter the common 512-cycle block SE of .501 on the gap. One deletion leaves 7168 C or 28672 G points on the affected twist. C price maximum block SE .0128. [Larger repeat and decision rules](https://github.com/jjoshua2/open-problems/blob/b3dec7d020772a2b74bc420965b907f93b491108/research/heg-periodic-fields/dilation33/next.md). No PR.

**Replay.** Use [the signed sampler](../library/code/direct-shared-angular.md) and [fixed commands](https://github.com/jjoshua2/open-problems/blob/b3dec7d020772a2b74bc420965b907f93b491108/research/heg-periodic-fields/dilation33/shortC.md#replay-and-next-step) after the fresh G export. Run `bash dilation33/confirm.sh` from research/heg-periodic-fields for the compact replay and checksum checks. [Split driver](https://github.com/jjoshua2/open-problems/blob/b3dec7d020772a2b74bc420965b907f93b491108/research/heg-periodic-fields/dilation33/splitsC.py) and [batch runner](https://github.com/jjoshua2/open-problems/blob/b3dec7d020772a2b74bc420965b907f93b491108/research/heg-periodic-fields/dilation33/repeat33.sh). The clean export passed the compact checks. Only preparation and build probes were exercised for the longer repeat.
