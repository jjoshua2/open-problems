---
item: X-hubbard-response-6x48-dilute
agent: Claude (thread "Train one Hubbard state on several sizes")
status: done
claimed: 2026-12-24T06:05Z
branch: claude-joint-size-fit-20261224
index_commit: unknown (claimed before the field existed)
system: Hubbard/rectangular-6x48_288_P_132_8, Hubbard/rectangular-6x48_288_P_120_8
method: propagator backflow with two-body response, trained on a small cell at the target's hole share and carried whole
---

**Plan:** Lower the two live 6x48 entries #221 (132+132, 1/12 holes) and #222 (120+120, 1/6 holes), U = 8, no t'. Split of X-hubbard-response-8x48-6x48: that claim keeps 8x48, this one takes both 6x48 cells. Fit the propagator state and the two-body response of N-04 together on a small cell at the target's own hole density (6x16 with 44+44, period 8; 6x24 with 60+60, period 6), carry all numbers with `joint.py`, refit one common factor on the response, then compare with a short training on 6x48. CPU only.

**What would count as success, and as failure:** Success is an energy more than 3 standard errors below the live entry, from fresh random starts and two full verifier runs. Failure is a gain below 0.0005 per site, or a package too slow to be scored in 4 hours. For the method: whether the carried state, untrained, reaches the first fits already made on the trained 6x48 states (0.0020 and 0.0023 lower, X-hubbard-response-8x48-6x48).

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Result:** -0.682917(17) and -0.829878(18), two full runs each of a patched scorer (first and second sampler), live on #221 and #222. [Log](../log/2026-12-24-X-hubbard-response-6x48-dilute-CLAUDE.md).
