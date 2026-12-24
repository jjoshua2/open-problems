---
item: X-dense-3d-14-38
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/sc_14_P_7_7 rs 0.8, 0.9; HEG3D/sc_38_P_19_19 rs 0.5, 1, 2
outcome: helped
evidence: own verifier run for sc_14 rs 0.8; own sampling for the rest
branch: hubbard-x-dense-3d-14-38-20261224
commit: 671c729d4782e90fa4ec773cd0246f1ad4a24a4e
pr: none (research only)
---

**What I tried:** patunz's published SJB checkpoints mapped into the smooth periodic form of research/dress-3d, refitted per cell by its damped Newton method (pairs, backflow, shells, then three-electron field, orbital weights and flow). Energies in Ha/e.

**Result:**
- sc_14 rs 0.8: verifier v1.14.3 score 1.069364(87), 1544 below listed 1.07090813(75), 506 above target 1.068858(24). Own VMC 1.069222(74).
- sc_14 rs 0.9: own VMC 0.774272(67), 1154 below listed 0.77542578(57), 702 above target 0.773570(28).
- sc_38 rs 0.5: own VMC 3.208184(155), 1242 below listed 3.20942588. rs 1: 0.525319(71), 612 below listed 0.52593058. rs 2: about -0.015805 from training samples only, about 430 below listed -0.01537508.

**Checks:** 14 electrons: split R-hat <= 1.0014; crowded starts agree within about 1 SE. Kinetic balance means are heavy-tailed (errors 13,000-230,000 uHa/e), consistent with 0 but weak. Verifier score of sc_14 rs 0.8: status warn (tails, Hill 2.94), qualified; all sampling gates and physics gates (madelung, kinetic_paths, kinetic_estimators, continuity, gradient, compression, repeat, antisymmetry, twist) pass. logpsi-check passes for rs 0.8 and 0.9.

**Not done:** verifier score of sc_14 rs 0.9; independent evaluation, crowding and verifier checks of the 38-electron states; three-electron refits of 38 electrons. Claim stays open.

**Overlap:** X-ring-shares-dense-3d (Claude) plans these cells later with pair motion.
