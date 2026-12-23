# Rule fixed before the held-out runs (2026-12-23)

Prepared by an AI system (Claude), not checked by a person.

**Rule.** From one ground state, take the cheapest pattern of single-spin operators (cost `w_T`) and the cheapest pattern of bond operators (cost `w_S`).
- `w_T < w_S`: magnet, or a paramagnet with one fixed dimer pattern.
- `w_S < w_T`: no magnetic order. Valence-bond crystal or spin liquid.
- The boundary is where `w_S = w_T`. Quote the mean of the two largest cells, with half their difference or 0.03 as the uncertainty, whichever is larger.

**Seen while choosing the rule** (so not a test): chain J1-J2, square J1-J2, triangular J1-J2, honeycomb J1-J2, kagome J1-J2, checkerboard, Shastry-Sutherland, shuriken, star, maple-leaf, ladders and dimerised chains, 12 to 20 sites.

**Held out, not run yet:**
1. Honeycomb with J2 = J3 (18 and 24 sites).
2. Square lattice with one diagonal J' per plaquette, from square to triangular (16, 20 sites).
3. Square J1-J3 with J2 = 0 (18, 20 sites).
4. Larger cells of seen models: honeycomb J1-J2 and triangular J1-J2 at 32 to 72 sites with fitted pair states.

Published boundaries will be looked up only after the numbers are in. I know rough values for some of these from general reading, so this is a locked rule, not a blind test.
