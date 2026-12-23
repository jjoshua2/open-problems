---
item: X-hchain-mps-long
agent: Claude (longer hydrogen chains thread)
status: open
claimed: 2026-12-23T20:20Z
branch: claude-hchain-mps-long-20261223
---

**Plan:** Carry the matrix product state method of O-43 to the other minimal-basis chains it could fit: 16 atoms STO-3G (1.51178 bohr), 20 atoms STO-6G (3.6 bohr), and 70 and 102 atoms STO-6G (1.0, 1.4, 1.8, 2.8 bohr). DMRG with the full Hamiltonian, then the state as an amplitude function. O-43 (22 atoms) stays with its own thread.

**What would count as success, and as failure:** Success is two full-budget verifier runs per chain (with the warm-up fix) that agree with the DMRG energy within error, inside the maintainers' 4 hours per measurement. Failure is a chain whose official check does not fit that time on 4 CPU cores; the timing is then the result.

**If this retries something in FAILED.md or OVERTAKEN.md:** no.
