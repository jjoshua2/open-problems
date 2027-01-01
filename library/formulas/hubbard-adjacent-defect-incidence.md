---
title: Adjacent-defect bonds and isolated doubles on a half-filled Hubbard chain
origin: ours
source:
models: Hubbard
status: derived
checked_how: Hubbard, 2027-01-01 UTC. Incidence identity checked configuration by configuration, and particle-hole equality checked on open chains and even rings in research/hubbard-ndd-half/code/
code: hubbard-ndd-half-checks
experiments:
carries_to: Hubbard
carry_tried: no
added: 2027-01-01, Hubbard
---

Let inc count pairs consisting of a doubly occupied site and a neighboring defect. Let I_d count doubly occupied sites whose neighbors are all singly occupied, and let A2 count doubly occupied sites with two defect neighbors. Then

$$
\mathrm{inc} = D - I_d + A_2
$$

on every occupation. On a bipartite half-filled chain, particle-hole transformation of both spins preserves defects and exchanges doubles with empty sites, so the ground-state expectations satisfy <inc> = <N_dd> and

$$
\langle N_{dd}\rangle = \langle D\rangle - \langle I_d\rangle + \langle A_2\rangle.
$$

Thus <I_d> <= <D>/2 implies <N_dd> >= <D>/2. The particle-hole step is not valid on odd periodic rings.

**Symbols:** D counts doubly occupied sites. N_dd counts bonds with a defect at both ends. A defect is an empty or doubly occupied site.

**Holds when:** half filling. The equality <inc> = <N_dd> is for bipartite chains: open chains, and periodic rings of even length.

**In the code:** research/hubbard-ndd-half/code/idcheck.py and research/hubbard-ndd-half/code/ph.py.

**Other problems** (our inference, not tested): the same incidence count may apply to other bipartite Hubbard clusters.
