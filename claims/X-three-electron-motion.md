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
