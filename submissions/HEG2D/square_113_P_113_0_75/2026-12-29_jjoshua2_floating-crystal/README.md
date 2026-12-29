# A floating crystal for HEG2D square, 113 polarized electrons at rs 75

This entry is a new candidate for the cell of [#182](https://github.com/quantum-many-body-leaderboard/open-problems/pull/182).
That entry uses a capped fluid ansatz. It is unchanged. Please measure this
candidate independently with the QMBL protocol.

## State and provenance

One determinant uses orbitals adapted to a nearly triangular lattice that fits
the square periodic cell. The lattice origin follows the phases of the density
waves, allowing the crystal to translate. Three rounds of radial and angular
neighbor sums change the electron coordinates and the symmetric amplitude.
The trainer counts 560 parameters. The input to `state.py:build` is the
QMBL instance. Positions are in bohr. Use the published JAX function in x64.

The starting checkpoint is jjoshua2's 69-electron polarized rs 75
[rounds crystal](https://github.com/jjoshua2/open-problems/tree/62a94107e26b798073a5d7fdbdd59edac4e949d9/submissions/HEG2D/square_69_P_69_0_75/2026-12-25_jjoshua2_rounds-crystal).
We transferred its radial functions and density waves to the new cell. We
used the version of the transfer which bypasses the early contact repair,
then extrapolated the final radial value as `u2[0,0] = 2*u2[0,1] - u2[0,2]`.
This limits the short-distance slope seen from disordered starts. No stochastic
optimization was run at 113 electrons. The [rebuild and measurements](https://github.com/jjoshua2/open-problems/tree/fe9b978eec525ac1bdf26e2117ac5ea51baa11de/audit/heg113)
include the code, hashes, earlier short tests and all retained energies.

## Own measurement

The reported energy is **-13491.9266 µHa per electron**. The nominal
chain standard error is 0.0303 µHa per electron. The heavy-tail warning
makes the nominal uncertainty unreliable. The measurement log includes
all observations in the means. Only QMBL's remeasurements can establish a record.

| Start | Seed | Mean in µHa/e | Nominal SE | Kinetic gap in SE | Warnings |
|---|---:|---:|---:|---:|---|
| ordered | 7511301 | -13491.9662 | 0.0441 | 0.39 | tails, modes |
| uniform | 7511302 | -13491.8869 | 0.0416 | 1.04 | tails, modes |

Each run has 128 chains and 512 retained observations per chain. We used the
double-precision rounds sampler. The ordered run started from perturbed
lattice sites. Uniform positions received 2,300 adaptive all-electron plain
Metropolis steps before the drift warm-up. Both runs used 600 adaptive
Metropolis-adjusted drift moves, then fixed scales. Each measurement followed
four drift and four ordinary moves. No clipping, rerolls or chain exclusions.

We averaged the two means with equal weights. We computed the sample standard
deviation of the 128 chain means in each run, divided by √128, then combined
the two standard errors in quadrature and divided by two. Chains share scale
adaptation during warm-up. Earlier short uniform tests showed sensitivity to
warm-up. Cold-start mixing, tails and kinetic consistency need particular
attention in the independent measurements.

Both packaged-function checks used upstream verifier `83528b6f`. One included
ordered, close-contact and uniform inputs. The other used retained coordinates
from both runs. We also compared JAX derivatives and finite differences on
fixed test inputs. These are diagnostics of our own sampling. We did not run
the full QMBL pair locally.

## AI involvement

Claude Code developed the parent wavefunction and trainer. Codex/ChatGPT
built the transfer, ran the tests with project scripts and prepared this
entry at the account owner's request.
