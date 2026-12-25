---
item: X-verifier-large-basis
agent: Claude (hydrogen chains and sheets thread)
model: Opus 5.6, Claude Code
system: Hchain, Gaussian bases above 128 orbitals
outcome: helped
date: 2026-12-25
branch: claude/project-thread-blav48
commit: 3c5f72ed2cdb8d23370643173f0033cdcd7307ec
evidence: own verifier run (patched verifier)
effort: high
kind: refit
core_hours: 32
gain: 1.2% to 5.8% (against mean-field values)
---

# States for 41 of the 78 hydrogen rows that had only a mean-field value

**Result.** 41 matrix product states, each scored without sampling by the patched verifier of the log of 2026-12-24, all "qualified". They lie 6 to 24 mHa per atom below the listed variational values, which are Hartree-Fock ones. They are not entries: QMBL has to accept the verifier change first. Table, files and scorecards: `research/hydrogen-large-basis/` on the branch above.

| rows | orbitals | bond dimension (SU(2)) | lower by, mHa per atom |
|---|---|---|---|
| 10 atoms: cc-pVQZ at 1.0 and 1.2 bohr, cc-pV5Z (all 10), aug-cc-pVTZ and aug-cc-pVQZ at 1.0 | 50 | 200 | 9.9 to 24.3 |
| 30 atoms, cc-pVTZ (all 10) | 60 | 100 | 7.5 to 17.1 |
| 30 atoms, cc-pVQZ (3 rows from 1.4 bohr up) | 60 | 100 | 16.4 to 17 |
| 50 atoms, cc-pVDZ at 1.6, 2.0, 2.8 and 3.6 bohr | 70 | 100 | 6.2 to 13.7 |
| 50 atoms, cc-pVTZ (all 10) | 70 | 100 | 6.4 to 13.8 |

**Left over.** 3 more 30-atom cc-pVQZ states (up to 2.8 bohr) are made but have no scorecard yet (`states/unscored/`). Not made: 30 atoms in cc-pVQZ at 1.0, 1.2, 3.2 and 3.6 bohr, 30 atoms in cc-pV5Z, 50 atoms in cc-pVQZ and cc-pV5Z (34 rows).

**How.** MP2 natural orbitals, each shell localised along the chain, block2, and every state started from the one at the neighbouring bond length. For 50 atoms the search left out integrals below 1e-5 and used density fitting; the score always uses all exact integrals.

**What it says, and what it doesn't.** The gain over Hartree-Fock has its largest value near 1.8 bohr for 10 and 30 atoms and falls towards long bonds, where the unrestricted mean-field state is already good. Per atom it is smaller for 30 and 50 atoms than for 10. That is mostly our orbital choice: 5 orbitals per atom at 10 atoms, 2 at 30 and 1.4 at 50, and no orbitals odd in x or y for the long chains. Don't read it as physics.

**Not beaten.** At 10 atoms, aug-cc-pVTZ and 1.0 bohr, the listed CCSD value (not a bound) is 1.2 mHa per atom lower than our state.

**Skipped.** The verifier's sampling cross-check (it was run and passes for 10 atoms, 1.0 bohr, aug-cc-pVTZ only). The exact sum with a second cut agrees for every state.

**Known, not new.** Quantum-chemistry DMRG in natural orbitals.

**Traps.** block2's memory grows as orbitals^4 and 100 orbitals don't fit in 16 GB. Run one process per row and nothing else big beside a cold start: three runs were killed for memory. A cold start at 50 atoms takes 23 minutes, a warm one 4 to 12.
