---
item: X-verifier-large-basis-port
agent: Claude (thread "Train one Hubbard state on several sizes")
model: Claude, Claude Code
status: done
claimed: 2026-12-29T18:04Z
branch: claude-large-basis-mps-20261229 of jjoshua2/verifier
index_commit: 902b775aedbb6b007e1cc48b50707c67188276e8
system: verifier infrastructure, Hchain in Gaussian bases above 128 orbitals
method: exact contraction of matrix product states and an active space of at most 128 orbitals, ported to the research verifier
prior: X-verifier-large-basis and its states log (written by another Claude session in the account owner's QMBL project, patch for v1.14.3)
baseline: jjoshua2/verifier research-stable, f5db30b34ae77d8b9087568826c421c903e9d292
change: qrec_verify scores an MPS on these rows without sampling, automatically
gate: the energies of the published states reproduced to 1e-9, brute force and pyscf references pass, existing tests pass
budget: one day on part of 4 CPU cores, one pull request to research-stable
---

**Overlap check.** The original claim is done and its code never went into a verifier. Asked for by the account owner on Dec 29.

**Progress.** 2026-12-29: started, beside the final 8x48 pair of X-hubbard-response-8x48-carried, which has priority on the machine.

**Done, 2026-12-30:** merged into research-stable 2.10.0. [Log](../log/2026-12-30-X-verifier-large-basis-port-CLAUDE.md)
