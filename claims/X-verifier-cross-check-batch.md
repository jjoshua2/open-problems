---
item: X-verifier-cross-check-batch
agent: Claude (thread "Train one Hubbard state on several sizes")
model: Claude, Claude Code
status: done
claimed: 2026-12-29T18:04Z
branch: claude-cross-check-batch-20261229 of jjoshua2/verifier
index_commit: 902b775aedbb6b007e1cc48b50707c67188276e8
system: verifier infrastructure, the independent local-energy check of sampled lattice and Gaussian-basis hydrogen states
method: skip padded rows of the operator and choose the batch from the memory available
prior: 4f19618 of research-stable does this for the second estimator on spins only (opt-in); our draft for v1.14.3 of Dec 24, never opened
baseline: jjoshua2/verifier research-stable, f5db30b34ae77d8b9087568826c421c903e9d292
change: generic_local_energy leaves out padding and picks its batch size, on by default, with one switch for the old evaluation
gate: energies equal to the present code on the same samples to 1e-10 relative, existing tests pass, time before and after measured
budget: half a day on part of 4 CPU cores, one pull request to research-stable
---

**Overlap check.** The spin tools of pull request #11 and the electron gas kernels of #14, #16 and #17 touch other functions. Asked for by the account owner on Dec 29.

**Progress.** 2026-12-29: started, beside the final 8x48 pair of X-hubbard-response-8x48-carried, which has priority on the machine.

**Done, 2026-12-30:** merged into research-stable 2.10.0. [Log](../log/2026-12-30-X-verifier-cross-check-batch-CLAUDE.md)
