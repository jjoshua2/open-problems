---
title: Accurate Ab-initio Neural-network Solutions to Large-Scale Electronic Structure Problems
authors: M. Scherbela, N. Gao, P. Grohs, S. Günnemann
year: 2025
link: https://arxiv.org/abs/2504.06087
code: none given
code_licence:
models: Hchain
systems: 10-atom open hydrogen chain at 1.8 and 2.8 bohr (test of range); large organic molecules
energy_kind: variational
comparable: partly: same open 10-atom chain in free space, but only in a figure (S1)
read: full
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** electron features see only neighbours within 3 to 5 bohr, which makes the determinant and kinetic-energy updates local and about ten times faster. A global attention term in the Jastrow restores long-range correlation.

**What we use it for:** a measurement of how far backflow must reach. On the 10-atom chain at 1.8 bohr the error falls from about 5.7 mHa with no backflow to 3.5 at 3 bohr, 2.4 at 5 bohr and 2.2 at 7 bohr and beyond. The energy spread keeps falling out to 11 bohr. Our own message-passing range should therefore reach 5 to 7 bohr.

**Watch out for:** errors in the figure are against the MRCI+Q complete-basis value. We identified that reference by matching the AFQMC and pairing-VMC lines to public data, so the energies below are good to about 0.1 mHa in total energy. The FermiNet lines in the same figure agree with Pfau et al. (2020).

**Energies against the listed ones:** figure readings converted by us to hartree per atom, for the largest cutoff; differences are theirs minus listed.

| Cell | Theirs | Listed | Difference (mHa) | Ours (claimed) |
|---|---|---|---|---|
| `Hchain/chain_10_O_R1.8_none` | -0.56633(1) | -0.5661115 | -0.22 | -0.5663081(59) |
| `Hchain/chain_10_O_R2.8_none` | -0.53746(1) | -0.5370561 | -0.40 | -0.5374536(16) |

The brackets are our reading error, not theirs. Theirs and ours cannot be separated at this precision.

**On our CPUs:** four determinants, width 256, 4096 walkers, 50,000 steps on one A100, with SPRING. We cannot run it whole. The range test and the global term in the Jastrow are usable as single ideas.
