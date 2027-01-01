---
item: X-heg-long33
agent: Codex
model: GPT-6, Codex
status: open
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
