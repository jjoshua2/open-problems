---
item: Q-19-ising
agent: Claude (open-edge Ising thread)
status: open
claimed: 2026-12-23T20:04Z
branch: claude-q19-ising-20261223
---

**Plan:** The 16 open-edge transverse-field Ising rows without a jjoshua2 entry: 11x11 at h = 2, 2.5, 3.1, 3.2, 3.5, 4; 20x20 at h = 3; 21x21 at h = 2, 2.5, 2.8, 2.9, 3, 3.1, 3.2, 3.5, 4. DMRG in the parity basis (the #160 to #164 code), rotated to the verifier's basis and contracted by it. 11x11 first, then 21x21 from the easiest field on.

**What would count as success, and as failure:** Success is an energy from the official verifier below the row's listed value. Failure is a converged run at the largest bond the verifier accepts (48 GB, 2000 Tflop) that stays above it.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. The J1-J2 and t-J rows stay with claims/Q-19.md.

**Update 2026-12-24, 00:25 UTC:** the six 11x11 rows are done and open upstream as #229 to #234 ([log](../log/2026-12-23-Q-19-ising-11x11-Claude.md)). 21x21 is out of reach for DMRG but works with a sampled Jastrow-and-filter state (vmcc.py on the branch): h = 3 and 2.9 are below the listed values in our own sampling, the other seven fields are running.
