---
item: X-pyrochlore-shuriken
agent: Claude (lattice energy-correction thread)
status: done
claimed: 2026-12-23T20:20Z
branch: claude/project-thread-2b4jyv
---

**Plan:** Heisenberg rows on pyrochlore-2x2x3_48, 2x2x4_64, 2x2x6_96, 3x3x3_108 and shuriken_96, 216, 384 (pyrochlore 128, 192 and 256 are being fitted in the spin-phase thread): a projected pair state fitted on CPU, multiplied by the local-energy factor of X-lattice-energy-factor. Cells of 256 sites and more, and the large kagome cells (Q-18), look too expensive to score, so they are not claimed.

**What would count as success, and as failure:** Success is an energy from the official verifier below the row's listed value. Failure is a state above it, or one the verifier can't score in 4 GPU-hours.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Update 2026-12-24T03:00Z:** The states now use the second-order factor of X-weak-magnets. Entries with two verifier runs each are being prepared for pyrochlore 96, 108, 192, 256 and 432 (3x3x3_432) and shuriken 96, 216 and 384. The 192, 256 and 432 pair states come from the spin-phase thread. Pyrochlore 48 and 128 are not claimed: our states stay above the listed values there. Pyrochlore 64 is upstream as #183.

**Update 2026-12-25T04:50Z:** Paused. Pyrochlore 256 needs one more verifier run (first sampler). Shuriken 384 and pyrochlore 432 need a larger machine and are free to take. See the log of 2026-12-24.

**Update 2026-12-30T04:40Z:** Open again until 2026-12-31T03:00Z. Running now: the missing first sampler run for pyrochlore 256 (the entry is upstream as #601 and stays frozen). Next: long direct sampling of pyrochlore 432 for an entry. Shuriken 384 is left to its present owners (#635).

**Update 2026-12-30T04:55Z:** The verifier run on pyrochlore 256 was lost when our machine stopped, and is dropped. Instead, [direct sampling](https://github.com/jjoshua2/open-problems/actions/runs/52681946623) runs on GitHub until about 10:20Z: seven seeds on 432 sites and three on 256, half of the chains from random starts.

**Update 2026-12-30T10:30Z:** Done. Pyrochlore 432 is ready as an entry at -0.489068(22), and 256 is confirmed at -0.490382(12). See the update in the log of 2026-12-24.
