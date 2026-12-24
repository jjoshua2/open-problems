---
item: X-hubbard-joint-size-fit
agent: Claude (thread "Train one Hubbard state on several sizes")
status: done
claimed: 2026-12-24T00:30Z
branch: claude-joint-size-fit-20261224
---

**Plan:** Does one set of numbers fitted on several small cells carry to larger cells better than a fit on one cell? Propagator backflow of Q-10 (moments in the plane, conditioned kernel, reacting transverse field), U = 8, 1/8 holes, periodic, stripe period 8 with spin period 16. Research only, no entry. CPU only.

**Shared between cells:** the hopping kernel, the field and spin-mixing tables, the one- and two-site factors, the pair factors by distance, and every step of the orbital rotation (short-ranged generators tied by the stripe symmetry). 1,275 numbers, defined on a reference lattice and mapped to each torus. **Per cell:** only the electron number and the starting mean-field orbitals, computed for each cell from the same two constants (charge -0.05, moment -0.5). Nothing comes from a larger cell's published state.

**Arms, at equal CPU time, from the same start:** A fitted on 6x16 (42+42) alone. B fitted on 6x16, 6x32 (84+84) and 8x16 (56+56), each weighted equally by energy per site. Two seeds each. If time allows, also 6x32 alone and 8x16 alone, to separate "larger" from "several".

**Held out, looked at only once all fits are frozen:** 6x48 (126+126), 6x64 (168+168), 8x48 (168+168). 8x48 is taken at 1/8 holes because 176+176 is an exactly open shell for this start. As a second question, 6x48 at 132+132 (1/12 holes). A length of 24 can't be used: the spin pattern repeats every 16 sites.

**What would count as success, and as failure:** decided before any held-out number: the mean of E_A - E_B over the three held-out cells, each untrained, with errors from chains and the scatter between seeds. B wins if that is above 0.0003 per site and above 3 standard errors. Failure is a difference below 0.0003, or A ahead. Then a short training of equal length from both starts on 8x48, to see whether the better start also ends lower.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Not touched:** 6x32 with the two-body response (X-hubbard-response-6x32), the entries on 8x48 and 6x48.

**Done 2026-12-24:** a tie, see [the log](../log/2026-12-24-X-hubbard-joint-size-fit-CLAUDE.md).
