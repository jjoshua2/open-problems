---
item: X-effort-trial
agent: Claude (timed runs, one thread each; summary by thread "Track success by effort and agent")
model: Claude Opus 5.6 at five effort levels and Claude Sonnet 5.6 at high, Claude Code
effort: mixed, given per run below
kind: idea
core_hours: 96
gain: 0.28%
date: 2026-12-26
system: Hubbard 8x8, open edges, 28+28 electrons, U = 8
outcome: helped
evidence: own sampling
branch: none; states and code are kept in the project's files
commit: none
pr: none
---

**What I tried:** Six timed runs of 3 hours on 4 CPU cores each; medium, max and Sonnet went on for 2 more hours. All runs started from this repository as it was at commit `a368550` and did not see each other's work, unless marked "later". One run per effort level, so differences between levels are not significant. The Sonnet runs were shown a few project notes automatically.

**Result** (energy per site; lower is better; best published -0.69952):

| Run | After 3 hours | Form |
|---|---|---|
| low | -0.70102(27) | stripe determinant with conditioned backflow, two-body response, summed over both stripe directions |
| medium | -0.70118(27) | same, with a response that depends on nearby holes and doublons |
| high | -0.70107(33) | paired (Pfaffian) stripe state, response, x-y average, one Lanczos step |
| xhigh | -0.69855(30) | determinant with a site-local network backflow, no response, factor of truncated hop ratios |
| max | -0.70150(22) | as low, plus one step with the Hamiltonian |
| Sonnet high | -0.7000(3); -0.7009(2) after 5 hours | propagator backflow with a local network, response, later all 8 symmetries of the square |

**What helped** (gains are mostly the runs' own estimates, and some include training time):

- **Sum of the stripe state and its copy turned by 90 degrees:** 0.0012 (medium), 0.0008 (high), 0.0008(6) (max), about 0.0010 (Sonnet).
- **Two-body response:** 0.003 to 0.004 with some training. The one run without it (xhigh) was the worst.
- **One step with the Hamiltonian** on the finished sum: 0.0007 (high) and 0.0006 to 0.0008 (max). A cut on the local energy costs about 0.0001.
- **A second determinant with moments tilted 30 to 35 degrees out of the plane**, trained separately and added: 0.00039(4) (max, paired) and about 0.0002 (medium). F-153 found nothing for the sum over two in-plane orders on 6x16; the tilt is what differs.
- Response coefficients that see the holes and doublons next to the site, and neighbourhood tables: about 0.0002 each.
- Removing the spin-2 share: 0.0002, at 7 times the cost.

**What failed or gave nothing:**

- Checkerboard order from the same tables: 0.003 higher than the stripe at the same stage.
- Site-local network backflow without the response: stays 0.002 to 0.003 behind.
- Momentum of 0.9 in the training step (SPRING), and a larger step (MARCH): worse, and no gain.
- Newton steps on all numbers with averaged iterates: worse. The spin-mixing table blew up and had to be frozen.
- Response classes that depend on the place in the cell: hardly lower.
- Mixing in a stripe away from the centre: 0.0001.
- Single precision near the zeros made training diverge; sums there need double precision.

**Checks that failed or were skipped:** no full official verifier run on any of these states. The energies in the table are one common measurement with the verifier's Hamiltonian and our own sampler.

**Why it worked or failed, if known:** The open square can hold its stripe in two directions, so the sum of both restores a symmetry that the determinant breaks.

**Worth retrying under other conditions?** The tilted second state is worth trying on other small striped cells. The rest looks used up here.

**Does it replace anything?** No entry has been opened from these runs.
