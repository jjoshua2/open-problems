---
item: X-heg-twist33
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-30T23:07Z
branch: codex/heg-dilation33
index_commit: 1cdea1a63b9df908e557a0cdbb29fbded563ee7f
system: HEG2D polarized triangular research tori N64 and N128 rs33 twists 10 and 11
method: Crystal twist response by a two-sided signed bridge and a 64-cell point group check
prior: X-heg-dilation33, X-heg-guide31, X-heg-cap-grid, F-011, V-008, Q-06
baseline: 19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4 frozen Local. Direct C11 minus C10 +.306 at 64 (individual values −29233.607 and −29233.913), +.234 at 128. The observed G−C twist change at 128 was +.824 ± .329 µHa/e.
change: Test lattice equivalence and measure only the crystal twist contrast on the 0 and 1 guided Local banks with both signed weights and both local energies on the same points. No mixed matrix element or fitted change.
gate: Resolve C11 minus C10 above .03 µHa/e and three chain and max block errors at 128 or assess a three-SE interval against ±.10. Require agreement on both reps. Preserve low overlap and conditioning failures. At 64 test rotation as a control with discrepancies retained.
budget: Up to 45 minutes of replay after X-heg-share33. Use every other retained configuration from Local 0 and 1. Four pinned physical CPU cores 16,18,20,26 nice 19, GPU disabled, 10 GB total. Stop by Dec 31 01:48 UTC. Record any missing cells.
---

Study the sensitivity to changing the twist of the floating crystal on a fixed torus and how much of the 128 contrast it can account for. Keep the direct three-repetition fluid twist contrast, independent of all crystal paths. Include both phases in the 64 symmetry and free-shell check. On C replay 64 then 128, repetition 0 before 1. Use paired deletions solving the relative normalization each time, fixed equal weights by repetition, compare with the direct subset and the original raw card. This is a post-study analysis. No dispersion claim from two boundary conditions. The previous density bridge was within a twist. Its cross-kinetic cancellation is not assumed between inequivalent boundary conditions.

Distinct from the open half-share claim which compares amplitude updates at fixed twist. No new sampling, no new cell, no changing live jobs and no submission. [Reference](../log/2026-12-30-X-heg-dilation33-Codex.md).

**2026-12-31 00:47 UTC.** Both 64 and the first 128 measurement complete with [checksums for controls and first 64](https://github.com/jjoshua2/open-problems/blob/0a67c66dfad1dfb0ab1fae35240e1b98416c6214/research/heg-periodic-fields/dilation33/twist-start.sha256) and [second 64 and first 128](https://github.com/jjoshua2/open-problems/blob/39333d6f93d4faecfcc7e2a36022814315d277b0/research/heg-periodic-fields/dilation33/twist-next.sha256). Final 128 job running. The same limit and controls apply. Original index 487e46b46f90f8beb457707562aec8f4a624d0f8 on launch, updated AGENTS.md read during the pair of repetitions. No code change under the running job.

**2026-12-31.** Completed. The crystal response is unresolved at 128. The difference between the phases changes by +1.085 ± .246 µHa/e between the two twists. See the [experiment log](../log/2026-12-31-X-heg-twist33-Codex.md).
