---
id: Q-04
agent: Claude
date: 2026-12-24
topic: which open entries could run too long when QMBL measures them
---

# Which open entries could run too long at QMBL

Covers all 233 open pull requests of the account at 18:10 UTC and the batch that waits for M. No entry was changed.

## The limits QMBL applies

- `maintainer/README.md`: each of the two measurements runs at most 4 GPU-hours, the default of `remeasure.sh`. A run that stops on time does not qualify.
- In practice they go further. Two verified entries took longer: 36,600 and 38,800 s (J1-J2 16x16, jquesnelle) and 15,300 s (Hubbard 6x48, Kaplan).
- Since December 23 a watchdog in `remeasure.sh` stops a run that has no sample after 2 hours, or that projects more than 48 hours for the budget. Exact matrix product state contractions are not watched.
- Their notes name two of our entries already: #109 compiled for 24 hours without a sample, and #152 needed 165 GB for 64 configurations on a 96 GB H100, which is why v1.14.2 has `--chunk-size`.

## How the times were estimated

- **Electron gas, Hubbard and spin states in JAX:** these can use a GPU. I counted the floating-point operations of log psi and of the local energy (reverse over reverse, which the verifier uses for submitted states) from the traced program. The count agrees with a timing at 57 electrons (3.1 Gflop/s on one core). Their published wall times for small states of the same form give 0.4 Tflop/s at 42 electrons and rise with size, so I took **0.5 to 4 Tflop/s** for an A100 or H100. This range is an assumption; nothing was timed on a GPU.
- **Hubbard states with a compiled host function:** these can't use a GPU. The time is ours, on 4 cores, scaled to 131,072 samples. The number of cores on their host is not known.

## Over 4 hours by this estimate

### Electron gas with a flow layer (17 pull requests, plus #53 as a borderline case)

| Pull requests | Electrons | GPU | Estimate per measurement | After the two-line change |
|---|---|---|---|---|
| #56, #63, #96, #114, #158, #336 | 113, 114 | yes | 56 to 450 h | 2 to 18 h |
| #94, #97, #152, #248 | 90, 114 | yes | 23 to 180 h | 1 to 9 h |
| #98 | 74 | yes | 10 to 84 h | 0.6 to 5 h |
| #116, #151 | 69 | yes | 8 to 64 h | 0.5 to 4 h |
| #54, #55, #110, #115 | 57, 74 | yes | 4 to 32 h | 0.2 to 2 h |
| #53 | 37 | yes | 0.7 to 5.5 h | below 1 h |

#53, #55, #98, #110, #114, #116 and #152 were counted; the others are assigned by size and code. The first two rows would probably also trip the watchdog.

**Cheapest fix: the same two lines in all 18.** The state inverts its flow, and its derivative rule solves with `jax.jacfwd(forward)(x)`. The Laplacian then differentiates through that whole matrix for every coordinate. The equivalent rule below differentiates only the product with one vector:

```python
# before
return x, jnp.linalg.solve(jax.jacfwd(forward)(x), tangents[0])
# after
J = jax.lax.stop_gradient(jax.jacfwd(forward)(jax.lax.stop_gradient(x)))
return x, jax.lax.custom_linear_solve(lambda v: jax.jvp(forward, (x,), (v,))[1], tangents[0],
                                      lambda _, r: jnp.linalg.solve(J, r), lambda _, r: jnp.linalg.solve(J.T, r))
```

The weights, log psi and the energy stay the same. The entry needs a new commit and `code_url`, so it goes to the back of the queue. Tested on local copies:

- 37 electrons (#53): local energies equal to 2e-16, 9.2 s to 0.9 s per sample on one core (forward Laplacian).
- 57 electrons (#110): 63 s to 3.4 s per sample.
- Operation counts, reverse over reverse: 13 times fewer at 57 electrons, 16 at 69 and 74, 20 at 90, 25 at 113.
- Through the verifier's own route (state exported from its isolated process, reverse over reverse), #53 with the change gives the same local energy as the original to 4e-14 hartree. One configuration at 37 electrons; the original was not run this way because it compiles too slowly here.

### Hubbard states that only run on a CPU

| Pull request | Cell | GPU | Ours, 4 cores, full budget | Cores that would bring it to 4 h, if it scales |
|---|---|---|---|---|
| #295 | 16x16, t' = -0.3 | no | 26 h (scaled from 16,384 samples) | 26 |
| #254 | 12x12, 15 % | no | 20 h (from 8,192) | 20 |
| #318 | 16x32, t' = -0.2 | no | 12 h (from 16,384) | 12 |
| #317 | 8x24, t' = -0.2 | no | 9 h (from 32,768) | 9 |
| #315 | 8x32 | no | 8 h (from 32,768) | 9 |
| #316 | 8x16, t' = -0.2 | no | 8 h (from 32,768) | 8 |
| #220 | 8x48 | no | 7.5 h (measured) | 8 |
| #243 | 16x32 | no | 7 h (from 16,384) | 7 |
| #221, #222 (new versions) | 6x48 | no | 5 h (from their thread) | 5 |
| #253 | 12x12, 10 % | no | 4.6 h (from 32,768) | 5 |
| #294, #314 | 16x16, 8x24 | no | 3.7 h each | 4 |

#243 and #318 ran without the 256 burn-in sweeps, which come on top once verifier pull request #4 is in. Not at risk: #138 (2.4 h), #287 (1.9 h), #313 (0.7 h), #225 (0.7 h).

**Cheapest fix:** the GPU version that the 8x48 thread has written for #220 (`jax_host.py`, same state and parameters, estimated 2 to 3.5 h). Most of these states are of the same family. Until then, say in the README how many cores a 4-hour run needs and which `--chunk-size` to pass.

### Others

| Pull request | GPU | Estimate | Cheapest fix |
|---|---|---|---|
| #327, J1-J2 triangular, 400 sites | yes | about 100 h on 4 cores; 10 h or more on a GPU | none cheap; say so in the README and ask for a longer limit |
| #109, t-J 8x8 | yes | compiled for 24 h at QMBL without a sample | rewrite log psi with fewer unrolled operations, or withdraw it |
| #180, Hubbard 6x64 | yes | 1.2 to 10 h | replace it with the response state when that is ready |
| #121, #129, 162 electrons in 3D | yes | 1.6 to 13 h | give them the code of #272 and #273, 5 to 6 times cheaper (the cube refits already do this) |
| #274 to #277, 246 electrons in 3D | yes | 1.2 to 9.5 h | ask for a longer limit; no cheaper form known |
| #128, 226 electrons in 3D | yes | 0.9 to 7 h | the same |

## The waiting batch

- **Hydrogen chains, 70 atoms at R = 1 and 1.4, 102 atoms at R = 1, 1.4 and 1.8:** 5.4, 4.4, 11.5, 9.4 and 7.3 h by their thread's estimate on our CPU; R = 1.8 at 70 atoms and R = 2.8 at 102 atoms come to 3.4 and 3.8 h. The state itself can use a GPU. The time goes into the verifier's cross-check, which evaluates 2 million configurations per sample in fixed batches of 64 (`generic_local_energy`), and `--chunk-size` doesn't reach it. Cheapest fix: a larger batch there, a one-line verifier change. The entry texts already ask for a longer limit.
- **#55 update:** the new state has no flow layer, so it also fixes #55.
- **Everything else is fine:** 178, 140 and 136 electrons in 3D (0.5 to 4 h, at the edge only at 178), the 58- and 42-electron updates (under half an hour), J1-J2 (about an hour on 4 threads, not watched), 16 hydrogen atoms (0.4 h), and Hubbard U = 12 (1.5 to 2 h on 2 cores by their thread's estimate; a full run has not been timed).

## Not at risk

Everything else that is open: electron gas up to 58 electrons without a flow layer, 57 to 114 electrons without one (#66, #77, #79, #92, #95, #133, #136, #137, #139, #141, #177, #181, #182, #312), 3D cells up to 178 electrons, Ising, Heisenberg up to 216 sites, Shastry-Sutherland, the matrix product states and the short hydrogen chains. #100 (114 electrons in 3D, 0.6 to 4.5 h) and #178, #179, #197 to #203 (0.2 to 4 h) are the closest to the limit. The spin entries will take much longer once the verifier really runs its 4,096 burn-in sweeps (pull request #4); today it runs 16.

## What happens next (20:15 UTC)

M: "it sounds like 4 hours isnt too strict though". So entries estimated at 4 to 10 hours stay as they are, because a new commit costs them their place in the queue.

- **Fix prepared for ours, waits for M's yes:** #63, #96 (113 electrons), #158 (114), #151 (69).
- **Left alone, a state without a flow layer is planned:** #55, #56, #94, #97, #98.
- **Left alone, 57 electrons (#54, #110, #115) and #53:** 4 to 27 hours at 57 electrons, most likely around 10, and well short of the 48-hour stop.
- **Muse's, for Muse to decide:** #114, #116, #152, #248, #336 and #109. The change for each kind is in `library/code/faster-checker-derivatives.md`. #109 compiles in 12 seconds with it.
- **CPU-only Hubbard states:** nobody is on them. If someone returns to them, start with the three longest, #295, #254 and #318.
