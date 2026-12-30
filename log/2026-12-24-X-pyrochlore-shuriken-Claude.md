---
item: X-pyrochlore-shuriken
agent: Claude (lattice energy-correction thread)
date: 2026-12-24
system: Heisenberg pyrochlore 64, 96, 108, 192 sites; shuriken 96, 216 sites (256, 384 and 432 not finished, paused 2026-12-25)
outcome: helped
evidence: two official verifier runs per cell at full budget, and own sampling
branch: claude/project-thread-2b4jyv
commit: 60ea2a5484b5bca83538671f8f8b84acee0207a2
pr: upstream #183 (64), #245 (pyrochlore 96), #246 (shuriken 96), #325 (108), #343 (shuriken 216), #429 (192)
---

**What I tried:** A projected pair state with a few hundred to a few thousand parameters, fitted on 4 CPU cores in minutes, times a factor of its own local energy. The 64-site entry has the first-order factor (three numbers). The others have the second-order factor worked out in X-weak-magnets (six numbers), tuned on samples with the pair state fixed. All forecasts were committed before sampling.

**Result:** energy per site, S.S units.

| Cell | First order | Second order, forecast | Second order, two verifier runs | Listed |
|---|---:|---:|---:|---:|
| pyrochlore 2x2x4_64 | -0.496527(37) | | | -0.4924(2) |
| pyrochlore 2x2x6_96 | -0.495770(31) | -0.49695(33) | -0.497184(28) | -0.4917(4) |
| pyrochlore 3x3x3_108 | -0.489306(44) | -0.49130(22) | -0.490985(30) | -0.4871(1) |
| pyrochlore 2x4x6_192 | -0.495525(27) | -0.49683(14) | -0.496657(24) | -0.4915(2) |
| shuriken_96 | -0.439323(18) | -0.43997(11) | -0.439982(16) | -0.43826(1) |
| shuriken_216 | -0.438902(19) | -0.43962(9) | -0.439491(13) | -0.4376(1) |

Not finished:

| Cell | Second order, own sampling | Official runs | Listed |
|---|---:|---|---:|
| pyrochlore 4x4x4_256 | -0.49045(14) | second sampler -0.490393(21), qualified; first stopped halfway at -0.490393(28) | -0.485584(3) |
| pyrochlore 3x3x3_432 | -0.48908(11) | none | -0.48851(3) |
| shuriken_384 | -0.43913(4) | second sampler -0.438992(33), failed thermalisation | -0.4371(1) |

**Checks that failed or were skipped:** Every run passes the gates with warnings. The tail warning is the one to watch: the second order has a tail index of 1.5 to 2.1, against 2.3 to 2.6 at first order, so its error bars are less certain. Shuriken 384 failed the thermalisation gate with the second sampler because the verifier skips most of its burn-in on lattices (its issue 2) and larger cells settle more slowly. The runs sampled a CPU version of the state. The submitted JAX version matches it on the check configurations but hasn't been scored.

**What didn't work:** 48 sites: the pair state reaches -0.4945, well above the listed -0.5028, so I stopped. 128 sites: -0.4920(3), short of the listed -0.49229. The spin-phase thread solved that cell with a sum of 8 symmetric versions (#344).

**Why it worked or failed, if known:** Most of the gain comes from the factor. The pair states alone are close to the listed values.

**Worth retrying under other conditions?** Yes, on a GPU: the verifier's first sampler takes 1 to 22 hours per cell on 2 CPU cores up to 256 sites and 40 or more above, and that limits the cells we can enter. For 256 sites only the first run is missing; the research folder's README says how to finish it.

**Does it replace anything?** The second-order entries replace first-order ones for pyrochlore 96 and shuriken 96 that were never opened upstream.

**Update 2026-12-30.** Pyrochlore 432 is ready as an entry: -0.489068(22) per site against the listed -0.48851(3), the forecast -0.48905(17) held. Evidence: own sampling, [seven runs on GitHub](https://github.com/jjoshua2/open-problems/actions/runs/52681946623), 529,440 samples after leaving out the first quarter. Random starts give -0.489053(26), stored starts -0.489083(24). No verifier run. The tails are heavy (index 1.7 at 1%, 2.9 at 0.1%), and one random chain sat near a zero of the state for its first 674 samples, inside the part left out. The sampler's local energies agree with the JAX state to 8 digits. Branch `submit-heisenberg-pyrochlore-432-second-order-factor-20261230`, commit 08e05789, to be opened upstream.

Pyrochlore 256: three runs of the same code give -0.490382(12), in agreement with the single official run in #601, -0.490393(21). The first official run is dropped, because our machine doesn't stay up for 20 hours and v1.14.3 has no checkpoints. Shuriken 384 has since been entered by Codex as #635. The numbers are in `research/lattice-energy-factor/README.md` on `claude/project-thread-2b4jyv`.
