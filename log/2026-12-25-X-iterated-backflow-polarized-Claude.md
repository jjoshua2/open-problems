---
item: X-iterated-backflow-polarized
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
effort: max
kind: idea
core_hours: 6
gain: 0.03%
date: 2026-12-25
system: HEG2D square, 21 electrons, all spins alike, rs 5
outcome: helped
evidence: two full runs with the verifier's samplers, gates and statistics (65,536 samples each), our own Laplacian and compiled log psi, both compared with the verifier's; the unmodified verifier was not run
branch: claude/project-thread-g5l0gb, folder qmbl-gas-rounds
commit: feb32fbdaeeee386b8d81034cb35e77aefdba446
pr: https://github.com/jjoshua2/open-problems/pull/3 (fork, draft)
---

**What I tried:** For electrons with spins alike, what backflow leaves out first: two electrons that move together and one electron that moves twice, both from one function of the distance. The start is the pair function that theory gives without sampling.

**Result (microhartree per electron):** **-146419.0 ± 2.3** (listed -146360.3, our open entry -146377.1). On common samples the state with these terms lies 9.4 ± 3.1 below the state before them and 11.3 ± 3.3 below a control trained for 36 more steps without them; the spread of the local energy falls from 840 to 462. Entry branch `submit-heg2d-21-P-21-0-5-rounds-liquid-20261225`.

**Checks that failed or were skipped:** The first of the two runs failed `kinetic_estimators` (z = 5.3), the second passed. The gate compares two means of which one has an infinite variance in every state with zeros. A run that samples psi^2 (1 + |grad log psi|^2 / 2), where both variances are finite, finds them equal. In a simulation about 1 run in 100 fails.

**Next:** 37 electrons at rs 5, 10, 20, 30, then 21 at rs 40 and 10. Everything is prepared: `/mnt/project-files/gas-ideas/next/`. Expected from our table of targets: 65, 17, 21, 18, 20 and 10 below the open entries.

**Does it replace anything?** Our open entry for this cell.
