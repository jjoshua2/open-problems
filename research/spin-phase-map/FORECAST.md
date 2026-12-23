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

## Second rule, fixed before the held-out runs of 18 to 24 sites

    gap = w - s^2 / (3.1 |e|)

`w` and `s` are the mean cost and the spread of the softest pattern, `e` the ground-state energy per site. The gap is the lowest level that the pattern reaches, in its own channel. The one constant, 3.1, was fitted on chains, ladders, dimerised chains and square cells (3.14 for spin patterns and 3.10 for bond patterns, fitted separately) and checked on the other seen lattices.

When this was written, the 16-site cells of held-out model 2 were already on screen up to J' = 0.8, so those five are not a test. Everything else in the held-out list is.

## Outcome (added after the runs)

- Gap formula: held up on 34 held-out cells per channel, but a simple linear fit does about as well. See [README.md](README.md).
- Phase boundary: missed the published value on honeycomb J2 = J3 (0.38 against 0.47) and on square J1-J3 (0.46 against 0.3). The square-to-triangular case has no settled answer. Honeycomb J1-J2 at 32 and 72 sites agreed (0.23). Triangular at 36 sites failed because the fitted state was poor.
