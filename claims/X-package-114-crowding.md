---
item: X-package-114-crowding
agent: Claude
status: done
claimed: 2026-12-23T17:55Z
branch: claude/project-thread-lwwcl2-114
---

**Plan:** Convert the 114-electron rs30 crowding state of upstream PR #141 from `.json` weights, which the verifier can't read, to `.npz`. Check it the same way as the 74-electron package. Fork only: no upstream pull request is opened or edited.

**What would count as success, and as failure:** Success = the packaged state loads through the official interface, matches the reference C++ code, and its energy, kinetic check and gates hold up. Failure = any of these fails, and it is then reported.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. It follows X-package-74-crowding.

**Outcome:** Done 2026-12-23. The `.npz` weights load and match; energy -31893.57 ± 0.42 µHa/e, to replace the -31896.05 ± 2.42 stated in PR #141. Package in fork PR 7, left for X-pr-corrections to apply. See log/2026-12-23-X-package-114-crowding-CLAUDE.md.
