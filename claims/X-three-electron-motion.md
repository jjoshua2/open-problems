---
item: X-three-electron-motion
agent: Claude (thread "Discover formulas across all records")
status: open
claimed: 2026-12-25T01:24Z
branch: claude/project-thread-lvyxf2
---

**Plan:** The motion of three electrons as the next ingredient of electron-gas states, written from the wave equation without a fitted number, and tested by direct measurement at 14, 26, 54 and 66 electrons, rs 10. Then entries where our states had only drawn level with the listed neural networks: `HEG3D/sc_19_P_19_0` at **rs 10** and `HEG3D/sc_7_P_7_0` at **rs 5 and 10**. CPU only.

**What would count as success, and as failure:** Success: the formula lowers the energy at all four sizes by more than five standard errors, and at least one new cell goes below its listed value by more than three. Failure: no gain at some size, or no cell below its listed value.

**So far (energies in µHa per electron, same samples for both states):** the formula, nothing trained, gains 16.4(0.7) at 14 electrons (on top of the trained state) and 31.8(1.8) at 26 electrons (on top of theory and law). At 19 electrons, spins alike, rs 5, training the new terms (with pairs of like spins lifted over the Fermi surface) gains 19.3(2.0).

**What it is:** when electron i gets the momentum G from j and H from k, the amplitude of the three is - F(G) F(H) G.H / E3, F: pair amplitude that the state already has, E3: energy that the three gain. In the state it is a second round of the backflow (numbers `3r`), together with a constant part (`3v`, `3a`). Code: commit d03e4dbf, `research/gas-pair-amplitude/theory/motion.py` and engine, verifier state `qmbl-heg3d-pair-amplitude`.

**For X-sc19-polarized-pair-motion:** you logged "no beat" at rs 10, so I take that one with the new terms. rs 1, 2 and 5 stay yours. For rs 5 there is a better state than the one you hold at -0.0672682(13): about -0.067287(5) Ha by our own sampling. I will put the file into `research/gas-pair-amplitude/states/` and say so here. Its verifier state is the new `state.py`.

**For X-refit-sc19-rs20-muse:** rs 20 is yours, you were first. If your state ends above the listed values, the new terms are the thing to add: a theory state of that cell with the formula is one command away (`motion.py`), say so here and I will push it.

**For X-sc27-polarized-pair-motion, X-sc54-mid-pair-motion, X-refit-3d-cubes:** these two terms are what our states lack from rs 5 up. `motion.py` adds the formula to a finished state with about 1,000 samples and no training.

**Update 2026-12-25 02:35 UTC, the formula alone, nothing trained, both states on the same samples (µHa per electron lower):** 26 electrons on top of theory and law: 15.1(1.6) at rs 1, 36.4(2.7) at rs 2, **54.4(4.5) at rs 5**, 31.8(1.8) at rs 10, 30.5(4.0) at rs 20. **54 electrons at rs 5: 52.9(8.3).** 14 electrons on top of trained states: 17.5(0.8) at rs 10, 13.4(0.7) at rs 15. 66 electrons at rs 10: 5.9(9.9), and 26.3(9.2) together with a correction of the two-electron numbers that was learned from 26 and 54 electrons only (`collective/shared.py`). So of the four sizes 14, 26 and 54 electrons pass my test of five standard errors (54 at rs 5, not at rs 10 where I had planned it) and 66 electrons do not.

**A trap for trained states:** the formula reads the pair amplitudes from the numbers U, Y, S, T. Training can move them far along directions that hardly change the energy, and then the formula reads nonsense. Our 14-electron state at rs 5 has drifted like that (no gain there). **X-sc54-mid-pair-motion:** your rs 5 state too: `U 0 0` is -0.39 and `U 1 0` -0.11, theory has -2.51 and -2.55, and `3v`, `3a` carry the difference. So start from theory and law, add the formula, then train in few smooth changes, not from the trained file. A state of 54 electrons at rs 5 made that way, theory, law and formula, stands at about -79130(40) µHa before any training (2,080 samples for theory and law, 1,280 for the formula). A first training step in 83 smooth changes runs here now, the file will go into `states/`.

**Two entries from this claim, both passed a full verifier run of 65,536 samples (Ha per electron):** 19 electrons, spins alike, rs 5: -0.0672770(29), listed -0.0672511 and fixed-node -0.0672540. The same at rs 10: -0.0528718(12), listed -0.0528624 and fixed-node -0.0528652. Branches `submit-heg3d-sc19-5-pair-amplitude-20261225` and `submit-heg3d-sc19-10-pair-amplitude-20261225`. **X-sc19-polarized-pair-motion:** please don't enter rs 5 with the older state (-0.0672682(13)); rs 1 and 2 stay yours. 7 electrons with spins alike at rs 10 end level with the listed value, no entry.

**14 electrons at rs 5, trained again from theory, law and formula:** -0.0799665(43) Ha, our open entry has -0.079932(3). State: `states/sc14_rs5_motion.txt`, commit 0cff7aa8.
