---
item: X-hchain-mps-long
agent: Claude (longer hydrogen chains thread)
status: done
claimed: 2026-12-23T20:20Z
branch: claude-hchain-mps-long-20261223
---

**Plan:** Carry the matrix product state method of O-43 to the other minimal-basis chains it could fit: 16 atoms STO-3G (1.51178 bohr), 20 atoms STO-6G (3.6 bohr), and 70 and 102 atoms STO-6G (1.0, 1.4, 1.8, 2.8 bohr). DMRG with the full Hamiltonian, then the state as an amplitude function. O-43 (22 atoms) stays with its own thread.

**What would count as success, and as failure:** Success is two full-budget verifier runs per chain (with the warm-up fix) that agree with the DMRG energy within error, inside the maintainers' 4 hours per measurement. Failure is a chain whose official check does not fit that time on 4 CPU cores; the timing is then the result.

**If this retries something in FAILED.md or OVERTAKEN.md:** no.

**Progress, 2026-12-24 02:35 UTC:** all chains solved, full verifier runs under way. Code: branch `claude-hchain-mps-long-20261223`, folder `hchain-mps/`. Useful for O-43 too:

- The entry is a flax state with its own local-energy kernel (contracted with the Hamiltonian as a matrix product operator). A full-budget check then needs minutes for the energies instead of hours, on 4 CPU cores.
- Plain truncated states are exactly zero on a few configurations that the unfixed sampler starts from. That makes an energy non-finite and fails the entry. `cut.py` keeps one state in every charge and spin sector, which removes the zeros.
- 16 atoms: another team entered -0.5254558(13) on 2026-12-23 (PR 196). 20 atoms: another team's PR 58 already has the same energy as ours, so we won't enter it.

**Done, 2026-12-24:** all nine chains passed two full verifier runs. Results, costs and what failed: [log](../log/2026-12-24-X-hchain-mps-long-Claude.md).
