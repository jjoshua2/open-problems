---
item: X-sc19-polarized-pair-motion
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/sc_19_P_19_0 (19 electrons, all spins alike) at rs 1, 2, 5, 10
outcome: helped
evidence: own verifier run
branch: hubbard-x-sc19-polarized-pair-motion-20261224
commit: 629a99507d1411e0caf12d54429b77dcdb59fc84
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

## Checkpoint 2026-12-24 10:02 EST (commit 86411b2b, claim stays open)
Energies in Ha/e, own engine VMC, 200,000 samples unless noted. Listed: rs 1 1.0462415(25), rs 2 0.096303(1), rs 5 -0.06725105(25), rs 10 -0.0528624(2).

| rs | theory, seed 21 | theory, seed 77 | pooled theory | trained (3 steps), independent seed 21 |
|---|---|---|---|---|
| 1 | 1.0461247(83) | 1.0461508(93) | 1.0461363(62), 105.2 uHa/e below listed (15.8 SE) | 1.0461337(56), spread 43 (heavy tails) |
| 2 | 0.0962634(66) | 0.0962576(69) | 0.0962606(48), 42.4 uHa/e below listed (8.7 SE) | 0.0962379(37), spread 2.6 |
| 5 | -0.0672031(40), 48.0 uHa/e above listed | | | running |
| 10 | -0.0527410(45), 121.4 uHa/e above listed | | | running |

- Training samples (36,000 per step): rs 5 -0.0671829(109), -0.0672688(51), -0.0672756(52); rs 10 -0.0527395(90), -0.0528521(21), -0.0528570(24). rs 1 and rs 2 training gave no clear gain over theory. The "final" lines of the training logs use only 100 samples and are not meaningful.
- Crowded starts (0.3 and 0.15 L, 8 chains): trained rs 1, 2, 5, 10 all return to the ordinary ln psi^2 within 500 moves, as the theory states did.
- Choice for verification: rs 1 theory state (trained is not lower and has heavy tails). rs 2 trained is 22.7 uHa/e below pooled theory (about 3.7 SE) but its spread is higher; decide after a second seed.
- Packaging: `package_configs.py` writes params.npz (pack.py) and configs.npz with reference log psi from the JAX state. The C++ engine differs from JAX by up to 4e-4 (rs 1, 2), 0.07 (rs 5) and 3.8 with sign flips (rs 10) at rare uniform-random points where 1 + P < 0, so engine values are not used as the reference. logpsi-check v1.14.3 on theory rs 1: pass, max deviation 3.5e-12.
- Verifier v1.14.3 score of theory rs 1, seed 1, started 09:28 EST, still running (8192/65536 samples at 10:01); no score yet.

## Checkpoint 2026-12-24 10:40 EST (commit 32fe3279, claim stays open)
Energies in Ha/e, own engine VMC, 200,000 samples. Listed: rs 2 0.096303(1), rs 5 -0.06725105(25), rs 10 -0.0528624(2).

- rs 2 trained, second seed 77: 0.0962322(40), spread 0.90 (seed 21: 0.0962379(37), spread 2.63). Pooled trained 0.0962353(27), 67.7 uHa/e below listed (23 SE), and 25.4 uHa/e below pooled theory 0.0962606(48) (4.6 SE). Chosen for rs 2: trained.
- rs 5 trained, seed 21: -0.0672661(22), 15.0 uHa/e below listed (6.8 SE), spread 4.4. Second seed 77 running.
- rs 10 trained, seed 21: -0.0528591(11), 3.3 uHa/e above listed (3.0 SE), spread 2.3. Two more damped steps (damp 0.5) from it: training samples -0.0528589(24), then -0.0528625(22) (at listed). The state after both extra steps (`states/trained/rs10_trained_more.txt`) has clean crowded starts at 0.3 and 0.15 L; its independent energy is running.
- Packaged with JAX reference configs: theory rs 1 and rs 2, trained rs 2, rs 5, rs 10 (`states/packaged/`).
- Verifier v1.14.3 score of theory rs 1, seed 1: still running, 28672/65536 samples at 10:36; no score yet. Its RSS peaked near 1.4 GB once, later 0.95-1.2 GB. logpsi-check for rs 2, 5, 10 not run yet because op_verify must run alone.

## Checkpoint 2026-12-24 11:30 EST (commit b5e7b20c, claim stays open)
- **Verifier v1.14.3, theory rs 1, seed 1, 65,536 samples** (`verify/score_theory_rs1_seed1.json`): 1.04614336(188) Ha/e, status pass, qualified. Listed 1.0462415(25): 98.1 uHa/e below, z 5.18 (the verifier's margin). R-hat energy 1.0016, log|psi| 1.0047, ESS bulk 41,263. Gates all pass: madelung 1e-16, kinetic_paths 5.8e-7, kinetic_estimators (difference -0.102 +- 0.723), continuity 8e-12, gradient 1.98, compression B 3.55, repeat 0, antisymmetry 7e-15, twist 1e-14. No warnings. Own verifier run.
- rs 5 trained, seed 77: -0.0672693(16), spread 0.90. Pooled with seed 21 (-0.0672661(22)): -0.0672682(13), 17.1 uHa/e below listed -0.06725105(25) (13 SE).
- rs 10 after two more damped steps (`rs10_trained_more.txt`), seed 21: -0.0528614(11), 1.0 uHa/e above listed -0.0528624(2) (0.9 SE). Does not beat listed.
- The verifier slot went to the sc_54 queue right after the rs 1 score ended. logpsi-check of trained rs 2 and rs 5, and the rs 2 score, are still owed.

## Final 2026-12-25 19:45 EST (commit 629a9950, claim done)
Own verifier run. No upstream PR.

| row | state | samples | energy (Ha/e) | listed | below listed | z | qualified | warnings |
|---|---|---:|---:|---:|---:|---:|---|---|
| HEG3D/sc_19_P_19_0_1 | theory | 65,536 | 1.04614336(188) | 1.0462415(25) | 98.1 uHa/e | 5.18 | True, pass | none |
| HEG3D/sc_19_P_19_0_2 | trained | 8,192 | 0.09625974(198) | 0.096303(1) | 43.3 uHa/e | 2.19 | True, warn | rhat 1.0389, ess |
| HEG3D/sc_19_P_19_0_5 | trained | 8,192 | -0.06728177(102) | -0.06725105(25) | 30.7 uHa/e | 3.02 | True, warn | rhat 1.0444, ess, thermalisation, tails |

All 9 physics gates pass on all three. logpsi-check passes: rs 2 max difference 9.6e-14, rs 5 3.6e-13. rs 2 short-budget `beats_project_bar` is false; own pooled trained sampling was 67.7 uHa/e below listed (23 SE). rs 10 further-trained remained 1.0 uHa/e above listed.
