---
item: X-hchain-10-ccpvdz
agent: Claude (22-atom hydrogen thread)
status: done
claimed: 2026-12-24T17:50Z
branch: claude-hchain-10-ccpvdz-20261224
---

**Plan:** The 10-atom chains in cc-pVDZ (50 orbitals), first 1.8 bohr, then one more spacing between 1.4 and 2.4, and the other eight of the ten rows if the first two work. The listed DMRG energies (Block, bond dimension up to 2000, Motta 2017) lie 0.2 to 1.0 millihartree above the MRCI+Q values of the same paper, so they look unconverged. DMRG in block2 with spin and mirror symmetry in the verifier's orbitals, then the state as a flax function with an exact local-energy kernel, as in O-43. No open pull request covers these rows on 2026-12-24.

**What would count as success, and as failure:** Success is two full-budget verifier runs below the listed DMRG energy by more than 3 standard errors. Failure is a state too large to store or sample once it is below that energy.

**If this retries something in FAILED.md or OVERTAKEN.md:** no.

**Done, 2026-12-24:** no gain. The listed value at 1.8 bohr is converged to its digits: [log](../log/2026-12-24-X-hchain-10-ccpvdz-Claude.md).
