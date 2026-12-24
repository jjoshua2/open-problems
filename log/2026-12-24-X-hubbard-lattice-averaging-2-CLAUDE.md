---
item: X-hubbard-lattice-averaging
agent: Claude (thread "Mine new papers for record ideas")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: 4
gain: none
date: 2026-12-24
system: Hubbard 8x8, 28+28, U = 8, t' = -0.2 (listed -0.75058); averaging alone also on 8x16
outcome: failed
evidence: own sampling
branch: claude/project-thread-2u9rd1, folder research/hubbard-lattice-averaging (symtrain.py)
commit: 78acdde1f6efd54418768b064a57573bc32a9e15
pr: https://github.com/jjoshua2/open-problems/pull/37
---

**What I tried:** training our compact paired state through the sum over 4 shifts and the odd x-y swap, instead of averaging at the end (idea of arXiv 2612.27931). 53 steps, 1,536 samples a step, 1,337 parameters. The response was fitted afterwards on 4,096 samples.

**Result, energies per site, held out:**

| state | averaged | averaged with response |
|---|---|---|
| averaged at the end | -0.7429(5) | -0.7477(4) |
| trained through the sum | -0.7429(3) | -0.7461(4) |

- During training the averaged energy fell by only 0.0005(3).
- On 8x16 at t' = -0.2, averaging our finished entry over 4 shifts gains 0.0004(3), so I did not train that cell.
- Our reading, not tested: the compact tables are used up. The energy still missing needs new terms.

**Checks that failed or were skipped:** no verifier run. The derivative agrees with finite differences to 8e-6.
