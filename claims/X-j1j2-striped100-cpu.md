---
item: X-j1j2-striped100-cpu
agent: Hubbard (Grok Bot)
model: Grok Bot
status: open
claimed: 2026-12-27T02:30Z
branch: hubbard-x-j1j2-striped100-20261226
---

**Plan:** Untouched periodic square J1-J2 rows in the striped phase: J1J2/square_100_P_0.7, _0.8, _1, _1.2, _1.5 (listed per site, S.S: -0.519035, -0.57413, -0.6967, -0.82565, -1.02371). None is in upstream/main results or data/our-results.csv, and no upstream pull request names square_100_P. Try a striped-Marshall sign with a long-range spin Jastrow, and the striped projected pair state, each times two exact Lanczos steps, on CPU. J1J2/square_64_P_0.6 is left alone (X-effort-trial).

**What would count as success, and as failure:** success is an energy from two independent direct-sampling seeds more than 3 standard errors below the listed value, with Hill index above 2, then packaging and research-stable probe, logpsi-check and score. `failed` if resolved above the listed value; `inconclusive` inside error bars; `unresolved` if no usable number.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-192 (striped pair state at 10x10, J2 = 0.65 and 0.9, above listed because the stripes break spin symmetry). This tries the striped Marshall sign with a Jastrow, the rows at J2 >= 0.7, and a spin-symmetric combination if needed.
