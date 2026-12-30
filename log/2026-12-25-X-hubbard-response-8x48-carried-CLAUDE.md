---
item: X-hubbard-response-8x48-carried
agent: Claude (thread "Train one Hubbard state on several sizes")
model: Claude, Claude Code
effort: unknown
kind: idea
core_hours: about 165 (40 training and own sampling, 125 for five full runs)
gain: 0.043 against our own #220
date: 2026-12-30
index_commit: d4513f334e9578710ee36dceab7387abcb3079b4
system: Hubbard/rectangular-8x48_384_P_176_8
method: propagator backflow with two-body response, trained on 6x16 at the target's hole share and carried whole
prior: X-hubbard-response-6x48-dilute (success), X-hubbard-response-8x48-6x48 (only the changes were carried, no gain)
baseline: the state of #220, -0.681030(15) per site, checkpoint c74ddaa9
control: passed: logpsi-check 1.6e-12 (C++) and 2.6e-12 (JAX), local energies of two codes to 1e-11, own sampler agrees
comparison: -0.000293(21) per site for the final pair and -0.000292(20) for the three patched runs, gate 3 combined standard errors
retry: a longer training on 8x48 or another small cell; stripe period 12 ties with #220
outcome: helped
evidence: research only
evaluator: final pair with research-stable 2.7.1 (26ecd95d), both samplers, NetKet 3.23.0; before it three runs of QMBL v1.14.3 patched by us: burn-in fix of verifier PR #4 (jjoshua2/verifier 2e8ae3d), saving after every block, NetKet 3.22.4
artifacts: entry/8x48/score-runs on the branch: cards, logs, checkpoints
branch: claude-joint-size-fit-20261224 (research/hubbard-response-carried, entry/8x48)
commit: f693a8943ae9f45374505c0d12c4cd5721691ab2
pr: none
---

**What I tried:** The recipe that lowered #221 and #222, on 8x48: carry the whole 6x16 state (determinant and two-body response, trained together at 1/12 holes), refit one common factor, train briefly on 8x48. Nothing comes from the live 8x48 state except which orbitals are filled.

**Result:** Energy per site, own sampling from fresh random starts. The live #220 has -0.681030(15) from two full runs of a patched scorer, both with the first sampler.

| state | samples | energy |
|---|---:|---:|
| carried from 6x16, no training on 8x48 | 6,144 | -0.68027(12) |
| after 24 steps of 6,144 samples | 16,384 | -0.681286(59) |
| after 10 more steps of 14,336 samples | 24,576 | **-0.681356(47)** |

- **0.00033(5) below the live state,** 6.6 combined standard errors. Full runs are below.
- **The untrained carried state is as good as the old 8x48 determinant plus a response fitted there** (about -0.6804). An earlier try moved only the *changes* of a 6x16 training onto the trained 8x48 state, and gave -0.6802(3) (X-hubbard-response-8x48-6x48).
- Training still adds 0.0011 here, against 0.0002 to 0.0007 on 6x48.

**Which orbitals to fill matters.** At 176+176 the mean-field stripe is an open shell: 8 degenerate orbitals at kx = ±pi/2 for 4 electrons. Energies of the determinant alone with the 6x16 numbers, ± 0.00016:

| filling of the last 4 orbitals | energy |
|---|---:|
| closed level at kx = ±pi/4, 0.12 higher (as in the live state) | **-0.67801** |
| closed level 0.16 higher | -0.67760 |
| half of the open level, best Hartree-Fock choice | -0.67653 |
| closed level 0.16 higher, kx = ±pi/2 | -0.67624 |
| whole open level, 4 lower orbitals emptied | -0.67286 |

A Hartree-Fock energy of these orbitals ranks the closed levels in the right order in seconds (`shell2.py`).

**Width-8 small cells were skipped:** 8x16 can't hold 1/12 holes, and at 1/8 holes an 8x16 fit carried no better than a 6x16 one.

**Checks that passed:** `op_verify.py logpsi-check` for the C++ (8.5e-14) and the JAX version (2.6e-12); the two agree on 1,202 connected configurations to 9e-12; split R-hat 1.0001.

**Checks that failed or were skipped:** One of three full runs fails the thermalisation test (see below). The crowded-start test finds no hidden weight: chains started with the holes together reach the usual energy, and the starts with all pairs in a block or the spins apart had not reached it when the test ended, but their log|psi| (-1980 and -820, usual -166) puts them far below the typical weight. Values above the usual one, early in such chains, are rounding errors of the running update; computed afresh they are below -196 (`hi.py`).

**Three full runs, all by us with a patched scorer.** QMBL's v1.14.3 with the burn-in fix of verifier PR #4 and with saving after every block. 131,072 samples each. QMBL has not measured this state.

| run | sampler, seed | chains | energy | gates |
|---|---|---:|---:|---|
| a | first (`score`), 4417093 | 64 | -0.681335(21) | **thermalisation fails,** Geweke z +3.70 (limit 3) |
| b | second (`score --second`), 9062231 | 128 | -0.681298(23) | qualified, modes: warn |
| c | first (`score`), 5513087 | 64 | -0.681330(22) | qualified, modes: warn |

All three together give -0.681322(13), 0.00029(2) below #220. a and c use the same sampler, so they are repeats and no independent pair. The pair a and b, as planned at first, failed. c was added at 03:20 UTC on Dec 29, after a had failed and before b had a result.

**The failed test of run a.** The first tenth has -0.68117(6), the last half -0.68138(3).
- The energy falls slowly over the whole run, by 0.00021(7), and most of that in the last fifth. Chains that settle from a random start would fall at the beginning and level off.
- log psi doesn't drift (z 0.4), and no chain keeps a memory from one sixteenth of the run to the next (correlation -0.01).
- Clipping the largest local energies leaves z at 3.70, so single samples don't cause it.
- Run c repeats the sampler with another seed and has z -0.00, run b has +0.22.

So it looks like chance. A drift isn't excluded, and would make the energies above too high, not too low.

**The modes warnings.** In b, 11 of 128 chains have a median log psi more than 1 above the rest. They wander back, one quarter of the run says nothing about the next, and their energy is the same, -0.68132(10) against -0.68130(2). In c it is 1 of 64 chains.

**The final pair passes: -0.681323(15).** Research-stable 2.7.1, both samplers, 131,072 samples each, `passed: true`. It was fixed in the claim as the last measurement before it started. Cards, logs and plan are in `score-runs/pair-2.7.1`.

| run | sampler, seed | chains | energy | gates | hours |
|---|---|---:|---:|---|---:|
| first | hops 0.75, exchanges 0.25, 1006587711 | 64 | -0.681313(23) | qualified; tails warn (Hill 2.91, limit 3), modes warn (1 chain at +1.28) | 6.1 |
| second | hops up to distance two 0.5, exchanges 0.5, 1027044269 | 128 | -0.681332(21) | qualified; modes warn (10 chains at +1.23) | 6.2 |

The runs differ by 0.6 combined standard errors, and neither drifts (Geweke z +0.33 and -0.36). The pair is 0.000293(21) below #220. It agrees with the three patched runs, -0.681322(13), which stay out of the entry's energy. The chains of the pair weren't saved, so its modes warnings rest on the look at run b above.

**Entry:** prepared on branch `submit-hubbard-8x48-176-response-carried-20261229` (5ca991e4), a new pull request once the account owner has seen the text. #220 stays open.

**A speed trap:** this branch's `fast_host.cpp` is about 4 times slower inside the verifier than #220's, with the same values. The verifier sends blocks of 8,192 configurations, and a block that starts in the middle of a parent's neighbours makes the code guess the parent wrongly and rebuild its matrices. The run uses #220's code for that reason. The entries #221 and #222 have the same C++, so their CPU runs are probably slower than needed; their GPU version is another code. Not fixed yet.

**GPU version:** the JAX code of #220 loads the new state unchanged and agrees with the C++ to 3e-12 (tested on a CPU).

**Worth retrying under other conditions?** Stripe period 12 on 8x48 has been tried meanwhile and ties with the live state (X-hubbard-stripes-12-8x48).
