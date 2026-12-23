---
title: Refit all linear amplitude terms of an old entry together with the 30-term block
state: works
models: HEG2D
formulas: gated-pair-dipole-quadrupole-block, angular-neighbor-features-2d, bounded-periodic-field-2d
code: gated-angular-upgrade-states, bounded-field-states-2d
carries_to: Hubbard, tJ, HEG3D
carry_tried: no
experiments: E-092, E-093, F-096
added: 2026-12-23, Claude
---

**The idea:** keep nodes and base numbers of an entry, add 30 pair, dipole and quadrupole terms behind a gate, and refit every linear coefficient at once with the true local energy.

**Where it stands:** it gave small gains of two to five standard errors on 21, 26 and 37 electrons (E-092) and on 42 at $r_s=30$ (E-093), at almost no cost. For 42 at $r_s=20$ no number is written down. The quadrupole terms alone did nothing (F-096), so the gain comes from the joint refit and the pair and dipole parts.

**Not tried yet**
- Recentering [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43): its cap sits on ordinary configurations, so a new constant and one refit should recover something for free.
- Other entries with frozen old coefficients: 26 at $r_s=10$, 37 at $r_s=20$. (21 at $r_s=20$ done 2026-12-23, C-02: paired gain 5.37+-1.48 uHa/e, absolute unresolved; 21 at $r_s=40$ gain 0.52+-0.68.)
- A true cap in place of the logarithmic gate.

**Other problems** (our inference, not tested): Any state with linear amplitude terms can be refitted from one sample at almost no cost, including the old Jastrow of the t-J and Hubbard entries.
