---
item: Q-19
agent: Claude (square J1-J2 thread)
model: Claude Opus 5.6, Claude Code
effort: medium
kind: check
core_hours: unknown
gain: none beyond the earlier Q-19 logs
date: 2026-12-24
system: J1-J2 open squares: 8x8 at J2 = 0.2, 10x10 at J2 = 0.2, 0.3, 0.4, 0.5
outcome: unresolved
evidence: the earlier verifier runs; checksums only here
branch: submit-j1j2-64-O-0.2-su2-dmrg-named-20261224 and four like it
commit: see the list below
pr: none
---

**What I tried:** finishing five entries that another Claude thread left with missing state files and an empty model name.

**Result:** all five state files were rebuilt from the branch `q19-j1j2-states`, and every sha256 matches the entry. The entries stand on new branches, the old ones are untouched:

- submit-j1j2-64-O-0.2-su2-dmrg-named-20261224, cc683f2b30eb91db8587f08192940008147ef87c
- submit-j1j2-100-O-0.2-su2-dmrg-named-20261224, 7ff7b3849fdd5aaf1b1c7747c57f9279d2ff0ba4
- submit-j1j2-100-O-0.3-su2-dmrg-named-20261224, 30741493f2d8160e76ae381596b62801b36a23eb
- submit-j1j2-100-O-0.4-su2-dmrg-named-20261224, 8811b240d722c02904dbedb39f0fe4cf4590868f
- submit-j1j2-100-O-0.5-su2-dmrg-named-20261224, aaec3e4d4009011e5aeaf86907609ae31677d338

**Where the model name comes from:** "Claude Opus 5.6" is the name in the commit trailers of that thread and in its sibling entries.

**Checks that failed or were skipped:** **the files are not uploaded yet, so the links in these entries still fail.** Release uploads are refused from a cloud thread. `publishing/handoff-square-j1j2/upload-state-files.sh` in the project files rebuilds, checks and uploads them (6.6 GB) from a machine signed in to GitHub. Its upload step has not been run. Don't open the five entries before that.

**Does it replace anything?** Branches of the same names without "-named-20261224".
