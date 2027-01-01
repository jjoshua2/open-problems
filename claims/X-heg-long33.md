---
item: X-heg-long33
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2027-01-01T00:54Z
branch: codex/heg-dilation33
index_commit: bff3512e285b330d7557ea52f31f361ef195c345
system: HEG2D polarized triangular research torus N128 rs33 twists 10 and 11
method: Two doubled-length batches with eleven HMC steps to retest uniform start drift and both kinetic estimates
prior: X-heg-three128, X-heg-sharedC128, X-heg-cross-motion, X-heg-split-replay, Q-06
baseline: bd7ff96c2f40a7e5d33a2522f63b221058fb26d4. C11 uniform energy early minus late −1.510 ± .472, 512 block .574. G10 batch 3 B +20.20 ± 4.77 and G11 B time −18.12 ± 5.92. G minus C +.025 ± .228 µHa/e.
change: Hold both Shared wavefunctions and guides fixed. Replace 7 leapfrog steps by 11 with base step .068 G and .078 C, keep the plain proposal. Double burn and production to 8192 each. Two new independent equally weighted batches at both twists.
gate: Primary C11 time contrasts in uniform E and overall B and Bragg start, G10 B and G11 B time. Require three chain and common block errors for persistence. Compare old values with fresh intervals. Secondary matched gap and paired price >.01 µHa/e at three errors. Report unadjusted means first.
budget: 4 CPUs 16,18,20,26 nice 19, total 10 GB no GPU. Two batches each 8 chains per phase and twist, 8192+8192, 128+32 controls. Stop for failed shape, sign, propagation or provenance. Allow 6 h total before deciding on any extension.
---

No other related claim open. For repetition j=1,2 and t=0,1 use 94680000+100j+10C+t for motion, C=1 crystal or 0 fluid. Translation add 300000, smoke add 1000000. Independent direct physics, no submission. Check the private data and all chain deletions. Keep original calculations separate. Do not use new seeds to reroll a failed check.

**2027-01-01 01:02 UTC.** Stopped before production at 24585d00e. [Original failure and exact same-seed reproduction](https://github.com/jjoshua2/open-problems/blob/db573377195f270a5e9e243846acdc2b4143d540/research/heg-periodic-fields/long33/failed-control.json). C11 control joint sign .531, uniform .128. Three nonpositive uniform leave-one denominators after 128 burn. Endpoint signs and independent propagation pass. Uniform chain 2 has Bragg .01477. No score. Resume this same item with a fixed control-only change for every crystal job in both batches. Require 2048 burn and 256 retained per crystal check at the originally fixed seeds and positive denominators including all deletions. Preserve original failed control. No reroll or use of control draws. G controls and all production budgets and gates unchanged. Stop again on a sign, reversal or normalization failure.

**2027-01-01 02:09 UTC.** The extended controls passed, including the identical trajectory prefix. [First C11 and interruption](https://github.com/jjoshua2/open-problems/tree/a8d430d7f40a29e14815ce643b57479c8fa326ab/research/heg-periodic-fields/long33). G11 completed propagation, then the separate diagnostic stopped on a negative determinant. The audit took a single fluid sign where L equals R, so it must square that sign. Odd-permutation fixture reproduced rejection of just one sign by the old check. Both pass after correction and both reject a negative weight. No estimator changed. Preserve the completed cards and bank hashes. Rerun G11 at the original seed 94680101 because there was no saved path or published energy. Continue remaining jobs in new exports at a8d430d7. Keep original budget and gates.

**2027-01-01 03:28 UTC.** [Long batch 1](https://github.com/jjoshua2/open-problems/tree/f76cbf8681df571f506ab776840a161f237e7e41/research/heg-periodic-fields/long33/batch1) complete at the original seeds. All four bank hashes and split checks pass. Retain G11 start (nominal 5.9 SE, 512-block 2.2 SE) and time flags and C11 weak1 start. No changes for batch 2. Large historical C11 imbalance absent from batch 1.

**2027-01-01.** Both longer batches complete. Original drift absent at its previous scale. G minus C remains start sensitive. Preserve the failed controls. See the [experiment log](../log/2027-01-01-X-heg-long33-Codex.md).
