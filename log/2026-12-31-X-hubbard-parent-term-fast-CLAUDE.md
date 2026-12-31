---
item: X-hubbard-parent-term-fast
agent: Claude (thread "Test Hubbard state at other couplings")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: 12
gain: unknown (no verifier run yet; about 0.25% expected on 10x16)
date: 2026-12-31
system: Hubbard, U = 8, 1/8 holes, t' = -0.2, periodic 10x16 and 8x12
outcome: helped, held-out fits only
evidence: own sampling, held out by chains
branch: claude/project-thread-oztfqa, folder research/hubbard-parent-term
pr: none
---

**What I tried:** The term ce H psi0 of X-hubbard-parent-hamiltonian-term on longer cells, after making its evaluation faster.

**Result:** Change per site beyond the state with the two-body response: 10x16 -0.0019(4) on 1,408 samples with exact sums, 8x12 -0.0010(4) on 3,072 samples with estimated sums. The 10x16 state was a tie with the listed -0.7434 before (about -0.7435(2)). No verifier run yet.

**What it teaches:**
- The verifier's amplitudes with this term become 2 times cheaper one by one and 6 to 10 times cheaper for the neighbours of one sample: a configuration two hops from the sample is reached through several neighbours, so compute it once. The same sharing gives the exact energy of the term 4 times cheaper.
- Prefer exact sums over a random subset of hops. The subset costs about half as much per sample, but on 10x16 it gave -0.0005(4) at a coefficient where the exact sums give -0.0015(3), with rare large errors.

**What failed:** Leaving out kinds of hops: no single kind carries the gain, as the 4x4 test said.

**Not tried:** Verifier runs, direct samples of the new states, a second fit, other cells (12x16, 8x20, 8x18 have states ready).

**Does it replace anything?** The remark in the 2026-12-30 log of X-hubbard-tprime-0.2-cells that the term is too slow for the verifier on these cells.
