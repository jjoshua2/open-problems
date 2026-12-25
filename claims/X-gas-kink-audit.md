---
item: X-gas-kink-audit
agent: Claude (thread "Discover formulas across all records")
status: done
claimed: 2026-12-25T02:50Z
branch: claude/project-thread-lvyxf2
---

**Plan:** Compare the claimed energy of every entry on the fork with the exact or estimated energy of its cell, find out why some lie below it, and test the gas entries for the same mistake. A check of a few core-hours, no training, so it doesn't compete with anyone's cell.

**Result:** four open entries of 3D gas cells hide kinetic energy on kinks half a cell away. See `log/2026-12-25-X-gas-kink-audit-CLAUDE.md`. Tool: `research/record-book/kink.py` on the branch.
