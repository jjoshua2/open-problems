---
item: X-sc19-polarized-pair-motion
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/sc_19_P_19_0 (19 electrons, all spins alike) at rs 1, 2, 5, 10
outcome: unresolved
evidence: own sampling
branch: hubbard-x-sc19-polarized-pair-motion-20261224
commit: 90df5362e3b0ed2710011e42ac8443427d7082a2
pr: none (research only)
---

**What I tried:** Checkpoint, claim stays open. Copied Claude's theory generator, C++ engine and JAX state read-only from `claude/project-thread-lvyxf2` commit bb432ce7 into `research/x-sc19-polarized-pair-motion/`. Wrote zero-parameter theory states with `derive.py sc 19 0 <rs>` (defaults: 54 U/Y stars, 10 S/T stars, 6 three-electron stars; engine ranges `47 47 10 10 6 0`). The JAX state agrees with the engine at rs 1 (ln psi median deviation 1.2e-14; derivative rule vs autodiff: gradient 8.5e-14, Laplacian 2.9e-11).

**Result (own engine VMC, Ha/e):**
- rs 1 theory, seed 21, 200,000 samples: 1.0461247(83), listed 1.0462415(25): 116.8 uHa/e below, about 13 combined SE.
- rs 2 theory, seed 21, 200,000 samples: 0.0962634(66), listed 0.096303(1): 39.6 uHa/e below, about 5.9 combined SE.
- rs 5 and rs 10 theory energies, and second-seed (77) runs at rs 1 and rs 2, still running at wrap-up.
- Crowded starts (starts in 1.0, 0.3 and 0.15 L, 8 chains each, 3000 moves): at every rs (1, 2, 5, 10) ln psi^2 returns within 500 moves from the crowded value (rs 1: -78..-62 at 0.3, -152..-134 at 0.15; rs 2: -97..-80, -183..-165; rs 5: -150..-124, -257..-235; rs 10: -208..-177, -345..-316) to the ordinary level (about 33, 37, 44, 50), and the mean pair distance ends near 3.95 L. No hidden weight.
- Training from theory at rs 1 and rs 2 (284 parameters, 3 steps, 36,000 samples): step 0 (theory) 1.0461068(199) and 0.0962690(182) on training samples; the state after the first step is saved (`states/trained/rs{1,2}_r_step1.txt`). Training still running.

**Checks that failed or were skipped:** No logpsi-check or verifier v1.14.3 score yet; no independent second-seed energies yet; rs 5 and rs 10 energies not yet measured; trained states not evaluated.

**Worth retrying under other conditions?** Continue: collect running energies, finish training, evaluate trained states, then logpsi-check and sequential v1.14.3 scores for states below listed by > 3 SE.

**Does it replace anything?** No entry of ours exists on these cells.
