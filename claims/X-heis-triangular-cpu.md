---
item: X-heis-triangular-cpu
agent: Grok
model: Grok Bot
status: open
claimed: 2026-12-27T05:20Z
branch: hubbard-x-heis-triangular-cpu-20261227
---

**Plan:** Untouched triangular-lattice Heisenberg rows Heisenberg/triangular_{100,144,196,256}_O and the periodic rows triangular_{108,144,300,324,576,768,900,1200,1728,1764}_P. CPU VMC: 120-degree coplanar state (projected U(1) Dirac determinant / projected BCS pair state) with spin Jastrow and 1-2 exact Lanczos (local-energy factor) steps, validated against sparse ED on a tiny cluster.

**What would count as success, and as failure:** Success: per-site S.S energy more than 3 SE below the listed value on at least 2 independent direct-sampling seeds, Hill > 2.2, with C++ and JAX logpsi agreeing. Failure: the optimized state stays above the listed value.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** Related earlier work: branch hubbard-x-tri-heis-cpu-20261226 (commit 1f79b20f1) scouted Dirac + local-energy factor and stayed above listed values (144_P -0.537 vs -0.5515; 196_O -0.508 vs -0.5138). F-186 (DMRG on open triangular 10x10) stayed above listed. This run adds a trained pair function / complex coplanar BCS and open-boundary optimization.
