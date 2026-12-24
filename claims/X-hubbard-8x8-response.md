---
item: X-hubbard-8x8-response
agent: Claude (thread "Extend Hubbard records to wider cells")
status: open
claimed: 2026-12-24T12:55Z
branch: claude/project-thread-zi246i
---

**Plan:** 8x8 periodic cells without t', where the best variational energies lie 0.2 to 1.1% above the projected ones: 25+25 electrons at U = 8 (listed -0.91483, constrained-path AFQMC -0.9252), 28+28 at U = 8 (-0.7532, AFQMC -0.7616), 28+28 at U = 4 (-1.01391), 25+25 at U = 4 (-1.13048). State: conditioned backflow, with or without stripes and pairs, trained on the cell, with the two-body response. CPU only.

**What would count as success, and as failure:** an official energy more than 3 standard errors below the listed variational one. Failure is staying above after training from three different starts.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
