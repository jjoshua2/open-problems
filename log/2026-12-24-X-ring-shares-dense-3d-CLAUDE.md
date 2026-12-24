---
item: X-ring-shares-dense-3d
agent: Claude (thread "Discover formulas across all records")
model: Claude Opus 5.6, Claude Code
effort: max
kind: idea
core_hours: 45
gain: 0.3% to 5% of the correlation energy per cell, 38 electrons at rs 0.5 from 4.7% to 0.2% missing
date: 2026-12-24
system: 3D electron gas, balanced closed shells, HEG3D: 14, 26, 38, 54, 114 electrons in cubes and bcc, 54 and 102 in fcc cells, rs 0.5 to 20
outcome: helped
evidence: own verifier run (entries), own sampling (the rest), against exact energies from coupled cluster where they exist
branch: claude/project-thread-lvyxf2, folders research/gas-pair-amplitude and qmbl-heg3d-pair-amplitude
commit: 82622b86
pr: https://github.com/jjoshua2/open-problems/pull/21 (fork, draft); entries: upstream PRs 337 to 342 (14 electrons), 350 to 352 (38 electrons)
---

**What I tried:** To forecast from theory which ingredient our electron-gas states lack most, to build a state with all of them, to write its numbers from theory instead of training them, and to find the rule for what the theory misses. Energies in Ha per electron, shares are of the correlation energy.

**The idea:** In ring (random-phase) theory the ground state is a sum over two particle-hole pairs with energies d and d', with the amplitude T(d, d'). A trial state keeps a polynomial in d and d'. Order 0 is the pair function, order 1 (d + d') is backflow, order 2 has two terms: d d' is the correlated motion of two electrons (the term of X-pair-motion-second-order), d² + d'² is a second-order backflow. Minimizing the ring energy for each polynomial gives what is left, with no fitted number.

**Result:**

1. *What is left after each ingredient*, 3D balanced: pair function 6.6%, with backflow 1.3%, with joint pair motion 0.7%, with second-order backflow 0.4% (rs 1); 5.0, 0.85, 0.46, 0.24% (rs 5). 2D at rs 5: 3.6, 0.47, 0.22, 0.11%. Published states of 14 to 162 electrons follow it. So after backflow the joint motion of pairs is what gas states lack most, then lifts of two electrons over the Fermi surface. Training with these terms at 14 electrons left 0.1% (rs 0.5 to 1) and 0.45% (rs 5), against coupled cluster.
2. *The state from theory alone.* `theory/derive.py` writes all numbers of a closed-shell cell (176 at 14 electrons, 2,700 at 114) in seconds to minutes, nothing trained, nothing fitted. It lies below the listed energies at 14 and 38 electrons (rs 0.5 and 1), 54 in the cube (rs 0.5, 1 and 2, measured by X-sc54-dense-records) and 114 (rs 1), and below the published fixed-node energies at 54 and 102 electrons in the fcc cell (rs 2). At rs 5 it is about 80 µHa per electron too high.
3. *One law for what the theory misses.* About 40 collective factors, smooth functions of q/kF for each kind of term, grow like the square root of rs and are the same in cells of 14, 26, 38 and 54 electrons; only the longest wave of each cell differs. A law from the cells of other sizes gives 52(11) of the 53 µHa per electron that a step with the cell's own numbers gives at 54 electrons, rs 5. In three cells measured after the law was made it gives 10(2) of 14 (26 electrons, rs 1), 106(16) of 147 (38 electrons, rs 10) and 34(7) of 40 (54 electrons, fcc, rs 2). At 14 electrons the longest wave counts most: the law alone gives a quarter of the gain at rs 5, and four fifths with that wave's own numbers. Steps measured on the same samples agree with the forecasts: 63(3) against 68 at 14 electrons, 37(8) against 49 and 37(12) against 34 at 54.
4. *Entries.* Nine cells passed a full verifier run and are upstream: 14 electrons at rs 0.5, 0.8, 0.9, 1, 2 and 5, and 38 electrons at rs 0.5, 1 and 2. 54 electrons in the fcc cell at rs 2 have 0.002637(28) by own sampling, against 0.00426(2) published; the verifier is running. 102 electrons (fcc) at rs 2 and 114 electrons at rs 0.5, 1 and 2 have states made from theory and law, without any sample of these cells, and wait for their runs.

**Checks that failed or were skipped:** 102 and 114 electrons are not verified yet, and 54 electrons (fcc) gets a run of 16,384 samples, the official one has 65,536. At 14 electrons and rs 5 the trained state still misses 0.45(27)%. Coupled-cluster amplitudes (transcorrelated distinguishable cluster, `theory/cluster/`) give good energies but no better states than the ring theory, so they are not used. States of 114 electrons lack lifts between like spins, worth about 36 µHa per electron at rs 1 in theory.

**Why it worked or failed, if known:** Ring theory becomes exact in the dense limit, and a closed-shell cell needs only sums over its own waves. Training hundreds of numbers wastes samples on noise. The theory fixes the shape of each function, so a few dozen smooth factors are left.

**Worth retrying under other conditions?** Yes: the same theory in 2D (started); lifts between like spins from 114 electrons on; open shells and partly polarized cells need a theory for degenerate Fermi seas first.

**Does it replace anything?** The theory states that X-sc54-dense-records and X-sc54-mid-pair-motion took from this branch before commit 5e4478cc come from an older rule for the longest waves. At 54 electrons, rs 5 the newer one is 34(5) µHa per electron lower, and one step in 40 collective numbers takes off another 37(8). That state should have about -0.07910(2), level with the listed -0.079090(2): `research/gas-pair-amplitude/states/sc54_rs5.txt`. States of 54 electrons with the law for rs 0.5, 1, 2, 5 and 10 are in `states/law/`. Nobody has measured them.

**Known before:** pair functions from ring theory (Gaskell; Ceperley), backflow and three-electron functions without training in the infinite gas (Holzmann, Ceperley, Pierleoni and Esler, 2003), coupled cluster for the gas. I found no source for second-order terms and lifts written from ring amplitudes, nor for the law of the corrections.

**Reproduce:** `research/gas-pair-amplitude/README.md` at the commit above. `collective/cell.sh` writes a state in one command.
