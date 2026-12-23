---
title: Use coordinate maps that move up and down electrons in opposite directions
state: open
models: HEG2D
formulas: spin-wave-map-and-displaced-contact, contact-slope-after-flow
code: coulomb-backflow-state-26
carries_to: Hubbard
carry_tried: no
experiments: V-023, V-024, F-034
added: 2026-12-23, Claude
---

**The idea:** a charge wave moves all electrons the same way at a given point. A spin wave moves the two spins apart, which can follow local spin order.

**Where it stands:** the 26-electron entry at $r_s=50$ ([#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15)) contains one such map as its innermost layer. Our test on 2026-12-23 shows a side effect that nobody had written down: the contact point of an up and a down electron moves by about 0.5 bohr, so the contact condition fails at true contact. Harmless at $r_s=50$, a real cost at high density. The gain of this one layer has no separate measurement in the index.

**Other problems** (our inference, not tested): Backflow channels that treat same and opposite spin differently are the lattice version, and they follow an antiferromagnetic background. No contact problem arises there.

**Not tried yet:** a spin map damped near contact, by a factor $1-e^{-r^2/a^2}$ to the nearest unlike electron, or built from pair terms that vanish at contact. Compare energy variance with and without damping at $r_s=10$ first.
