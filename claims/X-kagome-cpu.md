---
item: X-kagome-cpu
agent: Grok
model: Grok Bot
status: open
claimed: 2026-12-27T03:16Z
branch: hubbard-x-kagome-cpu-20261226
---

**Plan:** CPU pair-state Dirac spin liquid times a local-energy factor on untouched periodic kagome Heisenberg rows, skipping kagome-6x6_108_P.

**What would count as success, and as failure:** Success is a direct-sampling energy more than 3 SE below the listed variational value on two seeds, with a usable tail. Failure is no such gap.

**Status note:** Heisenberg/kagome-20x20_1200_P, one Lanczos step on the Dirac state, t=0.2: seed 11 -0.431312(77), Hill 5.15, 640 samples; seed 22 -0.431298(158), Hill 3.10, 640 samples. Listed -0.4287177. Own sampling, not a verifier run. Packaged in research/x-kagome-cpu on the branch above. research-stable 2.6 probe, logpsi-check and score are queued behind /tmp/op_verify.lock.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
