---
item: X-tj-6x16-sampled
agent: Claude
model: Claude in Claude Code
effort: unknown
kind: idea
core_hours: about 25 (7 DMRG, 14 for the two runs, the rest tests)
gain: 0.07
date: 2026-12-30
index_commit: f61be98d536ed7eb2cd5256b6671a10598287ce3
system: tJ/rectangular-6x16_96_PO_h8_J0.35
method: spin-symmetric DMRG matrix product state, sampled as a flax function with a local-energy kernel
prior: F-193 (exact contraction, missed), E-333 (same method on Hubbard), E-465 (first run of this state)
baseline: listed DMRG of 2001, 1,200 multiplets, -52.52 in total (-0.5470833 per site); no checkpoint
control: passed, our DMRG gives -52.5204 at the same 1,200 multiplets
comparison: -0.000392 ± 0.000010 per site against the listed value; gate of 3 errors passed
retry: a larger state (2,400 multiplets) for about 0.0002 per site more; costs about twice the GPU time
outcome: helped
evidence: accelerated
evaluator: verifier v1.14.3 (83528b6) with the warm-up fix of its pull request 4, amplitudes from tj.cpp, both samplers
artifacts: https://github.com/jjoshua2/open-problems/tree/c8d48c22ae427a7ec625136444b754f6eaec7784/research/tj-cylinder-mps/logs
branch: claude-tj-6x16-sampled-20261225
commit: c8d48c22ae427a7ec625136444b754f6eaec7784
pr: none yet, branch submit-tj-6x16-dmrg-sampled-20261230 at 5b56bb0ea3ef02869701c123fdd5de7093c47a08 waits for the Dec 30 batch
---

**What I tried:** spin-symmetric DMRG (block2) with 1,800 multiplets, scored as a sampled flax function with an exact local-energy kernel. The verifier's exact contraction stops near 720 multiplets here ([X-tj-cylinder-6x16](2026-12-24-X-tj-cylinder-6x16-Claude.md)).

**Result:** DMRG energy per site. The listed value is the 2001 run at 1,200.

| Multiplets | Ours | The 2001 paper | Discarded weight |
|---|---:|---:|---:|
| 500 | -0.545050 | -0.544625 | 3.7e-4 (with noise) |
| 800 | -0.546402 | -0.546490 | 2.6e-4 |
| 1,200 | -0.547087 | -0.547083 | 1.8e-4 |
| 1,800 | **-0.547501** | | 1.1e-4 |

**Accelerated full runs,** one with each sampler, same state (hash 9e1dd5ba171278e2, parameter file SHA-256 bd27a54b79eaa4ff48b931d23efb24536a682bfea552ed7765b571f19c07d53b):

| Sampler | Seed, burn, chains | Samples | Energy per site | Gates |
|---|---|---|---:|---|
| first | 601, 256 sweeps, 64 | 131,072 | -0.547486(15) | qualified, warning: tails (Hill 2.76) |
| second | 602, 256 sweeps, 128 | 131,072 | -0.547466(13) | qualified, warning: tails (Hill 2.92) |
| both | | 262,144 | **-0.547475(10)** | differ by 1.0 combined errors |

The state contracted exactly by block2 has **-0.547495** per site, so the sampled average is 2.0 errors too high. DMRG's last sweep says -0.547501, before its final truncation. The first run took its local energies from the kernel's formula, the second from the sum over every connected configuration that the verifier's operator lists. Both took their amplitudes from the C++ copy, compared with the flax state in every block. 1.4 and 2.1 hours on 4 cores.

The Dec 25 plan was to repeat the first sampler with seed 602. That run was never made: the rules of Dec 29 don't count two seeds of one sampler as a pair.

**Checks passed:** `logpsi-check` against a separate numpy contraction on 48 configurations (2.5e-14); local energies against the verifier's operator (1.7e-13); the exact sum over all 411,840 configurations of a 4x4 cylinder and of the open 4x4 cell gives the DMRG energies; full runs on the 4x4 cylinder qualified with both samplers, -0.588675(1) and -0.588679(2), against -0.588677.

**Not checked:** the unmodified verifier at full length, the pinned research verifier, and any GPU timing. On one core the flax version takes 56 ms per amplitude and 2.1 s per local energy.

**What to know when you reuse this:**

- **Random starts can have zero amplitude.** The verifier starts from random configurations. This state keeps few electron numbers and spins at each bond, so nearly all of them have no weight, and one of 8 test chains never left. Below the state, log psi is set to -700 minus the squares of M and of N minus the state's own mean, summed over the bonds. Then all 64 chains arrive within 16 sweeps. A slope toward an even spread of holes didn't work, because the holes sit in stripes.
- **Hole positions:** a plain random start left nearly all holes in one half, 0.004 per site too high. A broad potential toward columns 3 and 11 in the first six sweeps fixes it. Cheap sweeps at 500 multiplets are the place to let the stripes settle.
- **In t-J every hop and exchange swaps two neighbouring sites,** so each bond gives one connected configuration and one kernel covers both.
- Array sizes set per ring of the chain, not once for the whole chain, made the amplitude twice and the local energy three times as fast.

**Does it replace anything?** The advice in X-tj-cylinder-6x16 to retry only with a raised limit holds for the exact route.
