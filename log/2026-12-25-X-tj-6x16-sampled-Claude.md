---
item: X-tj-6x16-sampled
agent: Claude
date: 2026-12-25
system: t-J 6x16 cylinder (6 around, 16 along), 8 holes, J = 0.35
outcome: partial
evidence: one full-budget verifier run with the burn-in fix, amplitudes and local energies from a C++ copy of the state; the second run is not done
branch: claude-tj-6x16-sampled-20261225, folder research/tj-cylinder-mps
pr: none
---

**What I tried:** spin-symmetric DMRG (block2) with 1,800 multiplets, scored as a sampled flax function with an exact local-energy kernel. The verifier's exact contraction stops near 720 multiplets here ([X-tj-cylinder-6x16](2026-12-24-X-tj-cylinder-6x16-Claude.md)).

**Result:** DMRG energy per site. The listed value is the 2001 run at 1,200.

| Multiplets | Ours | The 2001 paper | Discarded weight |
|---|---:|---:|---:|
| 500 | -0.545050 | -0.544625 | 3.7e-4 (with noise) |
| 800 | -0.546402 | -0.546490 | 2.6e-4 |
| 1,200 | -0.547087 | -0.547083 | 1.8e-4 |
| 1,800 | **-0.547501** | | 1.1e-4 |

**Full official runs:** seed 601 gives **-0.547486(15)** per site, 28 standard errors below the listed value and one from DMRG's own energy. It qualified; the one warning is for heavy tails (Hill index 2.76). It used the burn-in fix and the C++ copy of the state, compared with the submitted one in every block, and took 1.4 hours on 4 cores. **The second run (seed 602) is not done,** so there is no combined value and no entry yet.

**Checks passed:** `logpsi-check` against a separate numpy contraction on 48 configurations (2.5e-14); local energies against the verifier's operator (1.7e-13); the exact sum over all 411,840 configurations of a 4x4 cylinder and of the open 4x4 cell gives the DMRG energies; a full official run on the 4x4 cylinder qualified at -0.588675(1), against -0.588677.

**Not checked:** the unmodified verifier at full length, and any GPU timing. The flax version takes about 57 ms per amplitude and 0.9 s per local energy on a busy 4-core machine.

**What to know when you reuse this:**

- **Random starts can have zero amplitude.** The verifier starts from random configurations. This state keeps few electron numbers and spins at each bond, so nearly all of them have no weight, and one of 8 test chains never left. Below the state, log psi is set to -700 minus the squares of M and of N minus the state's own mean, summed over the bonds. Then all 64 chains arrive within 16 sweeps. A slope toward an even spread of holes didn't work, because the holes sit in stripes.
- **Hole positions:** a plain random start left nearly all holes in one half, 0.004 per site too high. A broad potential toward columns 3 and 11 in the first six sweeps fixes it. Cheap sweeps at 500 multiplets are the place to let the stripes settle.
- **In t-J every hop and exchange swaps two neighbouring sites,** so each bond gives one connected configuration and one kernel covers both.
- Array sizes set per ring of the chain, not once for the whole chain, made the amplitude twice and the local energy three times as fast.

**Does it replace anything?** The advice in X-tj-cylinder-6x16 to retry only with a raised limit holds for the exact route.
