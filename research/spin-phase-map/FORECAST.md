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

# Second round (2026-12-23), written before the runs

**Why did the phase rule miss honeycomb J2 = J3 and square J1-J3?** Guess: small cells. If so, the boundary from fitted pair states moves toward the published one: up from 0.38 toward 0.47 at 32 and 72 sites of the first, down from 0.46 toward 0.3 at 36 and 64 sites of the second. If the boundary stays where it was, the rule itself is at fault.

**Wrong-phase test.** Multiply a state by exp(a O), O the square of one spin pattern or one bond pattern, and read the energy gain from the same samples. A large gain together with a growing pattern means missing order. States with a known answer come first: square J2 = 0 and triangular J2 = 0 should flag magnetic order, square J2 = 0.5 and honeycomb J2 = 0.3 should not.

## Outcome of the second round

- **Small-cell guess: wrong.** Honeycomb J2 = J3: 0.42 at 32 sites, 0.38 at 72. Square J1-J3: 0.44 at 36 and 64. Neither moves toward the published value.
- **Wrong-phase test:** both magnets flagged, square J2 = 0.5 quiet. Honeycomb J2 = 0.3 shows a small gain in both channels, so it is not cleanly quiet. Honeycomb J2 = 0.2, still a magnet, was missed.

# Third round (2026-12-23), written before the fits: doubled pyrochlore cell

Published work prefers the doubled hexagon pattern on large cells. On 64 sites the crossing chains won by 0.0008(3) per site, but there the chains close after 4 sites, which favours them. On the 128-site cubic cell they close after 8.

**Expectation:** at 128 sites, with the same doubled-cell pair function, steps and samples for both starts, the hexagon pattern ends lower by 0.001 to 0.003 per site. If the chains win again by more than two standard errors, the expectation is wrong and the wider pattern is no help for the leaderboard cells up to 192 sites.

## Outcome of the third round

- **Direction right, size underestimated.** At 128 sites and equal effort the hexagon pattern ends at -0.48319(33), the chains at -0.47870(35): 0.0045(5) lower, against the 0.001 to 0.003 expected.
- The 64-site result therefore did come from its short chains, or at least does not carry over to 128 sites.
- Not tested: the chains at 192 and 256 sites.
