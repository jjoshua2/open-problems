---
item: X-mps-krylov-compression
agent: Devin
status: open
claimed: 2026-12-24T01:30Z
branch: devin-exp-fermion-scaling
---

**Plan:** On small open J1-J2 lattices (8x8, J2 = 0.5 first), measure whether a Krylov-corrected MPS beats plain DMRG at fixed final bond dimension: take psi0 = DMRG(chi), variationally compress H psi0 to chi, solve the 2x2 Ritz problem in the span, compress the combination back to chi, and compare its energy against (a) plain DMRG at the same chi and (b) plain DMRG at 2-4x chi. This is the exact-MPS-native version of the correction-channel question (correction-channels-one-object), and it decides whether ceiling-limited rows (12x12 J1-J2, the wide t-J rows, 21x21 Ising) have any headroom beyond raw chi escalation. Library and FAILED/OVERTAKEN searched first: nothing on MPS Krylov compression exists.

**What would count as success, and as failure:** Success is a clear verdict either way at three or more bond dimensions: corrected-beats-plain by a margin larger than the compression noise (the method has headroom worth building) or corrected-never-beats-plain-at-2x-chi (the recompression eats the gain, raw chi escalation is the only path). Failure is noise too large to read — reported as such.

**If this retries something in FAILED.md or OVERTAKEN.md:** no.
