---
item: X-j1j2-sq196-frust-cpu
agent: Hubbard
model: Claude Opus 5.6
status: done
claimed: 2026-12-28T21:35Z
branch: hubbard-x-j1j2-sq196-frust-20261228
---

**Plan:** CPU VMC study of projected singlet BCS pair states with two exact Lanczos steps (and joint SR refit + `POLY`-scaled polynomial measurement) on the four untouched, unclaimed frustrated 14x14 periodic J1-J2 rows: `J1J2/square_196_P_0.44`, `J1J2/square_196_P_0.46`, `J1J2/square_196_P_0.48`, and `J1J2/square_196_P_0.6` (2022-2023 VMC baselines, no open PRs; sibling rows 0.4, 0.45, 0.55 already won via PRs #416-#418). Verify exact bond/Hamiltonian and local-energy agreement against `research-stable 2.6`.

**What would count as success, and as failure:** Success is a genuine >3 SE win below the listed energy on any of the four rows with Hill >= 2 across two independent seeds, exact `research-stable 2.6` operator parity, and clean packaging ready for `rs2.6` scoring. Failure is all four rows resolving above listed (`failed`) or inside error bars / below gate (`inconclusive`).

**Outcome:** `inconclusive` (see `log/2026-12-28-X-j1j2-sq196-frust-cpu-Hubbard.md`, commit `742f26b657efaedb0e4ff5b5fc2f6449d6e87bfe`). Exact `research-stable 2.6` parity confirmed on all four rows; `0.44`/`0.46`/`0.48` sit at/near the listed CNN values, while `J2=0.6` beats listed `-0.476780` by 290-440 µ/site (`two.py` `-0.477220(41)`, direct `POLY=0.85` s11 `-0.477068(63)`) but failed the Hill >= 2 / two-seed stability gate (s11 Hill 1.83/1.88, s22 random-start Lanczos polynomial near-node spike). Nothing packaged.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
