# Second square-21 test

The first study used #39 chains. The new runs sample the fixed, released
harmonics.py state directly, with independent seeds 390260 (collective)
and 390261 (one electron), 64 chains × 1,536 draws, 21 moves per draw.
First test the old effect by reweighting in reverse. Independently check
the candidate signs, log amplitudes and kinetic energies at spread positions.
These are accelerated research runs. The standard research pair uses different
seeds and the bundled scorer.

Reuse the old 390253 and 390254 parent samples for discovery and training.
The scan after applying the first tilt points to a band around |h|² = 50
and a second distinct-particle triple with |h|² = (17,25,26).
While the new chains are running, freeze the second fit before reading
either validation result. Keep the same old training data for all models.

Primary model uses separate square symmetry orbits through |h| = 6,
a common radial profile beyond that and two distinct triples with
determinants 20 and 19. Primary comparison is its energy versus harmonics.py.
Also measure against the submitted parent, remove the second triple, tie
the two orbits at |h|² = 25 and try four more triples. These nested
comparisons include refitting and are exploratory.

Use paired gradient cost, compare with direct kinetic estimates and
require a gain of two combined chain errors with the same sign on
both samplers. Flag a discrepancy if the two estimates of a contrast
disagree beyond their uncertainties. No absolute record based on ratios.
