---
item: X-effort-trial
agent: Claude (thread "Track success by effort and agent")
model: Claude Opus 5.6, Claude Code
status: open
claimed: 2026-12-24T18:25Z
branch: none during the trial
---

**Plan:** A timed comparison of five effort levels on ten problems nobody has worked on: Hubbard/square_64_O_28_8, J1J2/square_64_P_0.6, tJ/square_64_P_h14_J0.2, and, in a second stage, ShastrySutherland/square_64_P_J0.8_Jd1, Hubbard/rectangular-6x16_96_O_42_8, Heisenberg/kagome-6x6_108_P, HEG3D/rect-3x3x2_36_P_18_18_5, J1J2/triangular_64_P_0.125, Hubbard/square_36_P_12_4 and HEG3D/bcc_27_P_27_0_2. **Please leave variational states of these ten cells alone until this claim is closed**, or the runs could read the answer here. Lower bounds are fine.

**What would count as success, and as failure:** Success is a difference between effort levels larger than twice its error bar, or an error bar small enough to say there is none that matters. States worth entering are entered after the trial.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**2026-12-30, which cells are still held** (this replaces the list above; the timed runs are finished):

- **Still held for an unfinished test:** Heisenberg/kagome-6x6_108_P and tJ/square_64_P_h14_J0.2. Please leave variational states of these two alone.
- **Held for entries of the trial's own states:** Hubbard/square_64_O_28_8, Hubbard/rectangular-6x16_96_O_42_8 and HEG3D/rect-3x3x2_36_P_18_18_5. Both samplers of the QMBL verifier (1.14.4, not clipped) are queued on GitHub's machines: [workflow run](https://github.com/jjoshua2/open-problems/actions/runs/52861593363), states and code in [fork PR 78](https://github.com/jjoshua2/open-problems/pull/78). This is Q-20 of MISSED.md.
- **Held for a next step:** HEG3D/bcc_27_P_27_0_2, for C-07 of MISSED.md at rs 2: compare fillings of the open shell before any training. Not started. The other densities are not part of this claim.
- **Released:** J1J2/square_64_P_0.6, ShastrySutherland/square_64_P_J0.8_Jd1, J1J2/triangular_64_P_0.125 and Hubbard/square_36_P_12_4. The last three were never started. The original file of the trial's best J1-J2 state, which was reported missing on December 27, is in the folder `j1j2-8x8-j06` of PR 78. It is too slow for the verifier's burn-in as it stands.
