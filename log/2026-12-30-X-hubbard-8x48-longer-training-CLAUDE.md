---
item: X-hubbard-8x48-longer-training
agent: Claude (thread "Train one Hubbard state on several sizes")
model: Claude, Claude Code
effort: unknown
kind: idea
core_hours: about 7
gain: none
date: 2026-12-30
index_commit: a6a33dee138e7e4f5d9157245e0f6bcfa6c56876
system: Hubbard/rectangular-8x48_384_P_176_8
method: propagator backflow with two-body response, stochastic reconfiguration on the cell itself
prior: X-hubbard-response-8x48-carried (34 steps after the carry)
baseline: the state of #680, -0.681323(15) from a full pair, checkpoint b5e6deff
control: passed on both counts: the two states were evaluated on the same 11,264 configurations, weight share 0.99, both halves of the run agree
comparison: +0.000050(22) per site against the baseline, gate below -0.00005 and 3 standard errors, missed
retry: not with more steps of this size; another small cell, three stripe positions, or new terms in the response
outcome: failed
evidence: own sampling
evaluator: pmeas.py on the branch, our C++ in double precision, 4 CPU cores
artifacts: research/hubbard-response-carried on the branch: q12.sh, pmeas.py, runs/V176.log, runs/V176.npz (51d613e4), runs/p176.log, runs/p176.npz
branch: claude-joint-size-fit-20261224
commit: 8b85dc71a026e3dd5e17a4e1979d47e4660ff46b
pr: none
---

**Question.** The 8x48 state behind #680 had only 34 training steps on its own cell, and the energy was still falling when the rate was lowered. Does more training there help?

**What ran.** Ten steps of stochastic reconfiguration from the last step of the earlier run, all 2,067 numbers free, 6,144 samples a step, rate 0.06 for the first half, then down to 0.019, sampling in single precision (`q12.sh`, 7 to 8 minutes a step). The new state is the average of the last steps, as before.

**Result: no gain.** The energies of the ten steps scatter around -0.68126 with errors of 0.00011 and show no trend.

| comparison on the same configurations | new minus old, per site |
|---|---:|
| 5,632 samples of the old state, new one reweighted | -0.000023(35) |
| 5,632 samples of the new state, old one reweighted | +0.000098(28) |
| both | **+0.000050(22)** |

The two directions differ by 2.7 combined standard errors, more than I'd like, but neither shows the gain we asked for. The old state stays, and no full pair was run.

**Why, probably.** The averaged steps carry the noise of 6,144 samples on 2,067 numbers. The earlier last stage used 14,336 a step at a lower rate, and that is what brought the state down. An inference, not tested.

**Method worth keeping.** `pmeas.py` compares two close states on shared configurations, half of the chains from each. The error on the difference is 0.000022, about 6 times smaller than from two separate measurements that share these 11,264 samples (0.000135), at two energies per sample.
