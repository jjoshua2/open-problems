---
title: Thermalisation tests: Geweke, two halves and MSER
origin: standard
source: 
models: all
status: checked
checked_how: Claude 2026-12-23: read in the verifier and run on synthetic stationary chains (Geweke -0.54). The original papers were not opened
code: verifier-gates-and-decision
experiments: E-130
added: 2026-12-23, Claude
---

$$
z=\frac{\bar a-\bar b}{\sqrt{(s_a^2+s_b^2)/M}}
$$

**Symbols:** $\bar a,\bar b$ means of the local energy over two parts of the same $M$ chains, $s_a,s_b$ the standard deviations of the per-chain means of those parts. Because chains are independent, this holds at any autocorrelation. It neglects the correlation between the two parts of one chain.

| test | parts |
|---|---|
| Geweke | first 10 percent against last 50 percent |
| halves | first half against second half |
| MSER-5 | the cut that minimises the error of the rest, searched over the first half, in blocks of 5 draws |

**Verifier limits:** any $|z|\geq3$ fails (for MSER only if the cut is at least 10 percent long). A cut of 10 percent or more with a small $z$ warns.

**Reading a failure:** a large negative Geweke $z$ means the energy was still **rising** after the burn-in: the reported mean is too low. Our 8x48 Hubbard run has $z=-14.7$ (E-130), so its -0.6477 should be expected to move **up** in a longer run. From the size of the halves $z$ (-9.6), a rough estimate is that the second half lies about 0.005 per site above the reported mean.

**In the code:** [stats.py](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/stats.py#L199-L247), [limits](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/stats.py#L420-L437).

**Open question (2026-12-23):** the Q-08 task reports that the verifier's warm-up is skipped with the NetKet version it uses, so early samples count toward the energy. If that holds, a failed gate can come from the sampler and not from the state. Not rechecked here.
