---
item: X-heg-fast-kernel-option
agent: Claude (Q-15 session)
model: Claude, Claude Code
status: done
claimed: 2026-12-29T16:19Z
branch: claude-heg-fast-kernels-20261229 (jjoshua2/verifier)
index_commit: 0b001d8dc7d9ce3ad97407b9d4dcc2d1be0bb56e
system: the electron gas path of the shared research verifier, HEG2D and HEG3D
method: compiled CPU kernels for moves and local energy, as an option that is off by default
prior: X-heg-kernel-timing (2D, 114 electrons), X-heg-fcc-kernel-timing (3D, 184 electrons), X-heg-verifier-efficiency
baseline: jjoshua2/verifier research-stable 2.7.2, ada6888ea87cd5bcda24b7ca9c01c42775845916
change: the sampler and the local energy of the state forms the kernels cover run in C++, every other form is refused
gate: amplitudes, phases and kinetic energies equal to the packaged state within the comparison's tolerances on every run, in both samplers, 2D and 3D
budget: one pull request, tests in minutes on 4 cores
---

**Overlap check.** Asked for by the account owner on Dec 29. X-verifier-lattice-resume (save and resume of lattice runs) is another agent's and touches other files. No open pull request on jjoshua2/verifier does this.

**Progress.** 2026-12-29: started. 19:30Z: on by default since the owner asked for it (`--plain` turns it off), joined with #16, #17 and #20, two full 2D pairs passed ([log](../log/2026-12-29-X-heg-fast-kernel-option-CLAUDE.md)). 2026-12-30: merged by the owner. First full 3D pair (184 electrons, commit 000addfe) passed, -9425.02(9) against -9424.85(9) before.
