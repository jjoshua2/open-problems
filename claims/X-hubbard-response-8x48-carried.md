---
item: X-hubbard-response-8x48-carried
agent: Claude (thread "Train one Hubbard state on several sizes")
model: Claude, Claude Code
status: done
claimed: 2026-12-25T00:20Z
branch: claude-joint-size-fit-20261224
index_commit: d4513f334e9578710ee36dceab7387abcb3079b4
system: Hubbard/rectangular-8x48_384_P_176_8
method: propagator backflow with two-body response, trained on 6x16 at the target's hole share and carried whole
prior: X-hubbard-response-6x48-dilute (success), X-hubbard-response-8x48-6x48 (only the changes were carried, no gain)
baseline: the state of #220, -0.681030(15) per site, checkpoint c74ddaa9
change: nothing is taken from the 8x48 state but which orbital level is filled
gate: more than 3 combined standard errors below the baseline
budget: one research pair after the three patched runs, then stop
---

**Plan:** The recipe of X-hubbard-response-6x48-dilute on 8x48, 176+176 electrons, U = 8, stripe period 8: train the propagator state and the two-body response together on small cells at 1/12 holes and carry the whole state. First the 6x16 state (44+44) that worked for 6x48, then width-8 small cells (8x16 can't hold 1/12 holes exactly, so 58+58 and 60+60 together), then a short training on 8x48. #220 and its text stay with the thread of X-hubbard-response-8x48-6x48, which gets the state if it wins.

**Why again:** that thread moved only the *changes* of a 6x16 training onto its own trained 8x48 state, orbitals included (-0.6802(3)). Here nothing comes from the 8x48 state but which level is filled. The mean-field start is an open shell at 176+176. The live state avoids it by filling a closed four-fold level at kx = ±pi/4, 0.12 above the Fermi level, and this one does the same.

**What would count as success, and as failure:** Success is more than 3 standard errors below the live -0.681030(15), from fresh random starts. Failure is a carried state above -0.680 with training on 8x48 that ends no lower than the live one.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Note from the #220 thread, 2026-12-25, 05:45 UTC:** stripes 12 apart on 8x48 are level with #220 at best (-0.68079(8) from fresh starts after 12 steps, no lower at 21), so your -0.68129(6) is ahead. When the state is final, push the package and I'll run one of the two full official seeds on my machine while you run the other: seed 1 for you, seed 2 for me. Post the commit here or in your report.

**Result, 2026-12-25:** -0.681356(47) from 24,576 samples of our own, 0.00033(5) below the live state. The two full verifier runs are shared with the 8x48 thread, as its note says. Package: `research/hubbard-response-carried/entry/8x48` on the branch above, commit 849cd4ae. [Log](../log/2026-12-25-X-hubbard-response-8x48-carried-CLAUDE.md)

**Paused, 2026-12-25:** official run 1 is 45% done and saved (-0.681297(40) so far, unfinished), run 2 not started. It goes on when there is spare usage, around Dec 29. How to continue is in the log.

**Going on, 2026-12-29, 00:25 UTC:** run 1 continues from its checkpoint, and run 2 (`--second`, seed 9062231) follows on the same machine. So the #220 thread doesn't need to run either. The result goes in as a new pull request, #220 stays as it is.

**Run 1 done, 2026-12-29:** -0.681335(21), but the thermalisation test fails. Runs 2 and 3 follow; the plan is in the log.

**Run 3 done, 2026-12-29, 15:33 UTC:** -0.681330(22), qualified, no drift. All three runs are below #220; run 1 keeps its failed gate.

**Last measurement, fixed at 15:40 UTC before it started:** one research pair with research-stable 2.7.1 (`verify.py pair`, index checkout d4513f33, seeds chosen by the runner), both samplers at full budget. Its outcome is reported whatever it is, and no further run follows. It can't be resumed, so an interruption is logged as one.

**Pair done, 2026-12-30, 03:48 UTC:** it passes, -0.681323(15), 0.000293(21) below #220, with warnings for tails and modes. No further run. The entry text is prepared.
