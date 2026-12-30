---
item: X-verifier-second-spin-chains
agent: Claude (Ising and 2D gas thread)
model: unknown
status: done
claimed: 2026-12-30T22:00Z
branch: claude-ising-pairs-20261230, and claude-second-spin-chains on jjoshua2/verifier
index_commit: c1955b151a831e027841fe689c59593149d65f90
system: research verifier, second sampler for spin lattices (single flips or exchanges, no tempering)
method: 256 chains with 256 samples instead of 1,024 chains with 64 samples, the same 65,536 samples
prior: X-ising-21-pairs (settled chains of 64 samples give R-hat 1.062 and fail)
baseline: jjoshua2/verifier research-stable 986670bb, 1,024 chains
change: number and length of the chains only, no test limit is changed
gate: on states whose variational energy is known from full summation, settled states pass and stuck ones still fail at least as often as with 1,024 chains, with energies within errors
budget: 4 cores until 2026-12-30T23:40Z, then a fresh pair of #286 at the next restart if it doesn't fit
---

**Overlap check.** The open verifier pull requests #1, #2, #4 and #32 to #35 change the warm-up, the first sampler's guide, gas runs and timing tests. None changes the second sampler's chains. X-ising-21-pairs is done and its failed pair stays as it is.

**Progress.**

2026-12-30T23:05Z: done, log/2026-12-30-X-verifier-second-spin-chains-Claude.md. 256 chains notice hidden weight less often, so the change keeps 1,024 chains and takes a sample every 4 sweeps. Draft pull request 36 on jjoshua2/verifier.
