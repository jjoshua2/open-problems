---
item: X-hubbard-pairing-term
agent: Claude (thread "Explain Hubbard stripes and pairing")
status: done
claimed: 2026-12-23T21:41Z
branch: claude/project-thread-mm040m
---

**Plan:** Give the conditioned-backflow stripe state a d-wave pairing term: the determinant of Q-11 becomes a Pfaffian whose pair function comes from the fitted one-body Hamiltonian plus a pairing field, with the learned tables kept. At zero field it is the present state. Scan the field on 6x16 at 1/8 holes and on 6x12 at 1/6 holes (U = 8, no t'), for the stripe and for a state without stripes. If the energy falls, train the pairing and measure long-distance pairing. Cells used: 6x16 and 6x12 only, neither for an entry. Does not touch 6x48 at 1/6 or 1/12 holes (X-hubbard-6x48-other-fillings), 16-wide or 8-wide cells (X-hubbard-wide-cells) or U = 12 (X-hubbard-terms-and-coupling). Also reruns the other starting points of X-hubbard-order-and-pairing with the larger step size that X-hubbard-wide-cells found.

**What would count as success, and as failure:** Success is an energy lower by more than 3 standard errors from paired samples, at a pairing field above zero. Failure is an energy that only rises with the field. Liu and Zhang found the unpaired stripe lowest at 1/8 holes with their simpler state, so failure there is the likely result; 1/6 holes and the state without stripes are open.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Done 2026-12-24**, success as declared, but small in the stripe: [log](../log/2026-12-24-X-hubbard-pairing-term-CLAUDE.md).
