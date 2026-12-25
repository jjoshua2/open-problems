# Finer screening and larger-cell transfer
The same contracted Gaussian bound certifies H30 R=2.8 and H50 R=1.8.
In mixture_chain.py, each component v_mu has an independently chosen Gaussian
reference. A convex mixture of positive Coulomb minorants is still a positive
Coulomb minorant, and independent completion of squares can be summed with the
same weights. The one-body operator and constants combine linearly. The
spectral min-max step is certified again for each candidate.

The H10 R=1.8 search over more lambda, mu and q values improved the floor
from -0.768545 to -0.763520. A single reference won: mu=27/50, lambda=9/20,
q=1. The mixtures were not superior to the best single component. Both
fast and directed interval proofs pass; the small gain is from parameter
optimization, not evidence that mixing helps.

gaussian_band.py tests the valid additional kernel
(2/sqrt(pi))*(t-mu)*exp(-t^2*r^2) <= erfc(mu*r)/r
using the positive Laplace decomposition. Its best screen is worse than
the original bound, so no entry is registered. refit_reference.py is a
further experiment with signed mixtures of reference densities in the
same v_mu kernel, including interstitial and edge charges; not yet registered.
The dense H30 R1.2 and larger-basis fast arithmetic failures are retained,
not treated as certificates or solved by dropping directions.
