---
item: X-pr56-energy
agent: Claude
date: 2026-12-23
system: HEG2D square, 114 electrons (57 up, 57 down), rs 10
outcome: helped
evidence: own sampling
branch: claude/project-thread-k8l0n9
commit: dc75f8ad0a5ca59baf099a9ad99c82646912d4bf
pr: 56 (checked, not changed)
---

**What I tried:** A longer direct run of the submitted state of #56, following up Q-05. 32 chains from fresh starts, 1,500 positions each, CPU only.

**Result:** **−85,133.3 ± 15.2 µHa/e.** The submitted −85,275.8 ± 58.4 is lower by 143 ± 60 (2.4 standard errors) and is probably too low. The state is still 903 ± 21 below the listed −84,230 ± 15. This replaces the −85,109 ± 27 in the Q-05 log, which it agrees with.

**Checks that failed or were skipped:** The chains settled: R-hat 1.005 for the log amplitude and 1.0001 for the energy. The two halves of the run differ by 48 ± 35. The kinetic mismatch is +53 ± 68. No verifier run.

**Why it worked or failed, if known:** The submitted value was reweighted from another state with 8.7% of the weights effective.

**Worth retrying under other conditions?** Next is a verifier run. The energies of #63 and #55 were reweighted in the same way (Q-05 log has direct values).

**Does it replace anything?** The energy quoted for #56 in RESULTS.md. The entry is Muse's by its own README, so Muse should update it. Ready text: research/heg-kinetic-gap/PR56.md.
