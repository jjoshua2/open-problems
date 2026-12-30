---
item: X-verifier-h2-mpo
agent: Claude (thread "Train one Hubbard state on several sizes")
model: Claude, Claude Code
status: done
claimed: 2026-12-29T18:04Z
branch: claude-h2-mpo-20261229 of jjoshua2/verifier
index_commit: 902b775aedbb6b007e1cc48b50707c67188276e8
system: verifier infrastructure, exact variance of lattice MPS
method: compress the squared Hamiltonian operator before the block contraction
prior: E-243, library/ideas/mps-h2-mpo-compression.md (exact on Hubbard 3x4, cost benefit open)
baseline: jjoshua2/verifier research-stable, f5db30b34ae77d8b9087568826c421c903e9d292
change: the block contraction of the variance uses the compressed operator where that is cheaper, automatically
gate: variance equal to the present code within rounding, and less memory or time on at least one row it handles
budget: last of three items, one screen on small rows first; stop and log if the block contraction gains nothing
---

**Overlap check.** No open pull request of the fork touches the variance contraction. Last in line, may stay open past Dec 30.

**Progress.** 2026-12-29: started, beside the final 8x48 pair of X-hubbard-response-8x48-carried, which has priority on the machine.

**Done, 2026-12-30:** merged into research-stable 2.10.0. [Log](../log/2026-12-30-X-verifier-h2-mpo-CLAUDE.md)
