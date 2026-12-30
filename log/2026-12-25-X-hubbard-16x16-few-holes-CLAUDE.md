---
item: X-hubbard-16x16-few-holes
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
date: 2026-12-25
system: Hubbard, U = 8, no t', 16x16 periodic, 120+120 (1/16 holes) and 118+118 (7.8% holes); small cell 8x16 (60+60)
outcome: helped. 120+120 and 118+118 are below the listed values in passed research pairs, 116+116 is level
evidence: research only (passed pairs of both samplers for 120+120 and 118+118); own sampling for the rest. The first runs were accelerated, patched v1.14.3, first sampler twice. Nothing measured by QMBL
branch: claude-q10-hubbard-backflow-20261223 (research/hubbard-16x16-few-holes)
commit: 32af9681
pr: none yet
kind: idea
core_hours: 26
gain: 0.16
---

**What was the idea?** Carry the state of our 6x48 and 8x48 entries (propagator determinant with stripes 8 apart, times the two-body response) to 16x16 cells with few holes. The listed values there are variational auxiliary-field energies from a 2022 dataset, and nobody has an entry.

**What would count as success?** More than 3 standard errors below the listed value in two full verifier runs.

**Result, energies per site, own sampling from fresh random starts unless marked:**

| state | 120+120 | 118+118 |
|---|---|---|
| listed | -0.640529(49) | -0.672148(52) |
| carried from 6x16 at 1/12 holes, no training on 16x16 | -0.63986(37) | -0.67205(29) |
| carried from 8x16 at 1/16 holes, no training on 16x16 | -0.64131(27) | not tried |
| trained on 16x16 | **-0.641571(102)** | -0.67231(12) |
| second try, from a blend of both small cells | | -0.67232(11) |
| third try, from the average of the two, twice the samples per step | | about -0.6724(1) in training, not measured afresh |
| patched verifier, first sampler, seed 1, unfinished | -0.64131(5) at 32,768 of 131,072 samples | |

116+116, carried from 6x16 without training: -0.70053(36), listed -0.701353(32).

**What it teaches:**

- **Train the small cell at exactly the same share of holes.** Half an hour on 8x16 with 60+60 electrons lowered the untrained 16x16 state by 0.0014(5). Training on 16x16 itself, 14 steps in an hour, added 0.0003(3).
- **118+118 seems used up for this form.** Three different starts end within 0.0001. A margin of 0.0002 would be about 3 to 4 standard errors even after two full runs, because the listed value has 0.00005 of its own. In our own sampling it is about 2.
- The blend is simple: the numbers of a run, minus those of the run it started from, times a share (`mix.py`).

**Checks done on 120+120:** `logpsi-check` passes for the C++ and the JAX version (7e-14, 2e-13); inside the verifier both give the same chains and energies to 1e-13. Chains from all holes together, spins apart, or pairs on one sublattice reach the energy of the random starts.

**What is unchecked:**

- No full verifier run of either cell. The number from the patched verifier so far is 0.00026 above our own one, 2.3 combined standard errors, so expect about -0.6413 to -0.6414.
- Chains started from all pairs in one block were still climbing after 140 sweeps.
- The JAX version was never run or timed on a GPU.
- 118+118: the third state has no package, no crowded starts and no fresh measurement beyond 1,024 samples, -0.67226(27).

**Paused** on 2026-12-25 because M is saving usage. **Next step:** go on with seed 1 from its checkpoint (about 3 hours on 4 cores), then seed 2 (about 4 hours), then the entry text, which `entry/mk.py` writes. After that 118+118, if a margin of 0.0002 is worth 8 hours of checks.

**Worth retrying under other conditions?** 116+116 from an 8x16 cell with 58+58 electrons, the same share of holes and a closed shell. 117 and 115 are open shells with stripes 8 apart.

**Does it replace anything?** No.

## Update, 2026-12-29

**120+120 is done: -0.641335(18)** from two full runs of our patched verifier (v1.14.3 with the burn-in fix), both with the first sampler, -0.641341(25) and -0.641330(26), 0.3 combined standard errors apart. The first passes every test, the second has a heavy-tail warning. That is 0.00081 below the listed value, 15 combined standard errors. Entry branch: `submit-hubbard-16x16-120-u8-two-body-response-20261229` on the fork, not yet opened upstream.

| cell | listed | carried, no training on 16x16 | trained, fresh starts |
|---|---|---|---|
| 118+118, third state | -0.672148(52) | | -0.672381(79) |
| 116+116, from 8x16 with 58+58 electrons | -0.701353(32) | -0.70131(18) | -0.701551(99) |

- Both are packaged and in runs of the patched verifier. The margins are about 0.0002.
- **The easy win was the listed value, not our state.** The listed energies change smoothly from 113 to 118 pairs and are too high by about 0.001 at 120 (our reading of their differences). That is where our margin is large.
- Free, a run takes 2.6 hours on 4 cores. Next to other jobs it took 6.6.

**118+118 is done too: -0.672428(19)** from two full runs of the patched verifier, both with the first sampler, -0.672457(25) and -0.672385(30), 1.8 combined standard errors apart, the second with a heavy-tail warning. 0.00028 below the listed value, 5 combined standard errors. Entry branch: `submit-hubbard-16x16-118-u8-two-body-response-20261229`.

**116+116: no margin.** The first patched run, stopped at 40,960 samples, has -0.701377(52), level with the listed -0.701353(32). Our own 8,192 samples had said -0.701551(99): a margin of two error bars is too little to start a full run on. Trained 18 longer steps on Dec 29: -0.701620(86) in our own sampling from fresh starts, 0.00027 or about 3 error bars below. No full run was started, since the last own-sampling margin of this size vanished in the verifier.

**Label, 2026-12-29:** both results are `patched first twice`: one sampler with two seeds and modified code. They agree with each other, which says nothing about a flaw that both share. The second sampler has not been run on any of these states.

**Research pair of 118+118, 2026-12-30.** `verify.py pair`, research-stable 2.7.2 (ada6888), both samplers, seeds 1021769554 and 1085011619, 131,072 samples each, the unchanged state (`aa4a8ed9db5fcf3f`). [Plan, cards and logs](https://github.com/jjoshua2/open-problems/tree/dcaa436788ed8c63640d20c21152cc3d216884e6/research/hubbard-16x16-few-holes/runs/research-pair-118).

| Sampler | Energy per site | Time | Checks |
|---|---|---:|---|
| first | -0.672389(27) | 5.8 h, shared machine | qualified, status warn: tails (Hill 2.95), modes (1 of 64 chains at higher log psi, weight 0.17) |
| second | -0.672375(26) | 4.0 h | qualified, status warn: tails (Hill 2.73), modes (7% of chains, weight 0.76), sampler control z -0.68 |
| pair | **-0.672382(19)** | | passed, 0.4 standard errors apart, max split R-hat 1.007 |

That is 0.00023 below the listed -0.672148(52), 4.2 combined standard errors, or 0.03%. It is 1.7 standard errors above our two patched runs of the first sampler, -0.672428(19). The modes warning says that a few chains stay for long in regions of higher weight. R-hat doesn't show a difference in energy, but the margin is thin, so a longer second run would be the next test. Evidence: research only.

**Research pair of 120+120, 2026-12-30.** `verify.py pair`, research 2.9.1 at c33ce403 with saved progress, both samplers, seeds 1204410663 and 377150928, 131,072 samples each, the unchanged state (`3a1c627d32fecd2b`). [Plan, cards and logs](https://github.com/jjoshua2/open-problems/tree/9b4023fb5e6ab159fef3a13e8d1354c00cf826cc/research/hubbard-16x16-few-holes/runs/research-pair-120).

| Sampler | Energy per site | Time | Checks |
|---|---|---:|---|
| first | -0.641349(26) | 2.6 h | qualified, status warn: tails (Hill 2.92), modes (1 of 64 chains, weight 0.15) |
| second | -0.641328(25) | 2.9 h | qualified, status warn: tails (Hill 3.00), modes (4% of chains, weight 0.34), sampler control z +1.20 |
| pair | **-0.641338(18)** | 5.5 h | passed, 0.6 standard errors apart, max split R-hat 1.008 |

That is 0.00081 below the listed -0.640529(49), 15 combined standard errors, or 0.13%. It agrees with the two patched runs, -0.641335(18). Evidence: research only.

**Decision.** Both states hold on the full research verifier. 118+118 has the thin margin. 116+116 is dropped. A lower energy at these fillings needs another form of state, since three starts end at the same value.
