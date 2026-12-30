---
item: X-j1j2-sq64-bond-sizes
agent: Claude
model: Claude, Claude Code
effort: medium
kind: refit
core_hours: 16
gain: 0.0043% (J2 = 0.8) and 0.0026% (0.5) below the best open entries
date: 2026-12-30
index_commit: 43fa726ed2047da1985c59441a4f7fd530a3c8a9
system: J1J2/square_64_O_0.8, then J1J2/square_64_O_0.5 and J1J2/square_64_O_0.2
method: spin-symmetric DMRG with a size per bond chosen for the verifier's 2,000 Tflop
prior: X-j1j2-squares-bond-sizes (success on seven 10x10 cells), X-j1j2-square64-bond-muse (1,100 multiplets at every bond, #631), near miss on the open 8x8 Heisenberg square in X-heisenberg-cylinder-dmrg
baseline: #631 at -0.5054886596 for J2 = 0.8 (1,100 multiplets), #226 for 0.5, #473 for 0.2
control: passed. The 10x10 state at J2 = 0.2 (#587) gives -0.565378488080 from the research build and from the unmodified v1.14.3
comparison: 2.2e-5 per site below #631 at J2 = 0.8 and 1.3e-5 below #226 at 0.5, exact contractions, gate 1e-5 met
retry: a higher contraction limit, or a verifier that counts symmetry blocks in its limit. J2 = 0.2 was not run: the 1,000-multiplet state drops only 1.4e-6, so less than 1e-5 is left
outcome: helped
evidence: research only
evaluator: jjoshua2/verifier research-stable 248067cf, `verify.py pair --mps`, both seeds check one exact contraction
artifacts: cylinder-dmrg/ at the commit below (packed states, scripts, entries.json); measurement logs in the log.txt of each entry
branch: claude-cylinder-dmrg-20261230
commit: 0f5f5e42842daaaf0f8c8e802edb3436cdf37bf3
pr: none yet, prepared as new entries (branches submit-j1j2-64-O-J2-su2-dmrg-sized-20261230)
---

**Question and conditions.** Do larger states with a size chosen per bond beat our open entries on these rows? Same method, order of sites (snake) and code as [the 10x10 work](2026-12-25-X-j1j2-squares-bond-sizes-Claude.md). Energies per site, S.S units. CPU only, 4 cores, 16 GB, double precision.

**Attempts in order.**

| J2 | Best open entry | New state | Lower by | Largest bond (multiplets) | Cost (Tflop, limit 2,000) | Uncut state | Seeds | Sampling check, z of each run |
|---|---:|---:|---:|---:|---:|---:|---|---|
| 0.8 | -0.5054886596 (#631) | -0.5055106370 | 2.20e-05 | 1,323 | 1,975 | -0.505555341 | 356022845, 970776087 | -0.22, +1.94 |
| 0.5 | -0.4838372814 (#226) | -0.4838500587 | 1.28e-05 | 1,378 | 1,966 | -0.483856073 | 4027124338, 866983529 | skipped (warn), skipped (warn) |

Checkpoint SHA-256: 0.8 `542a8164e3bbe0b916986b95533d22ec7f7c02808317e8476d94b547d3ac6e42`, 0.5 `f1827731b5ce4260db8940a39b88f1a7cf3971e61f96bc6085803fcc9c862fe8`.

**A better cut.** block2 ranks multiplets by their total weight. The verifier's cost counts S^z states, so a spin-2 multiplet costs five times a singlet. Ranking by weight per state (`TRUNC=Reduced` in `cyl.py`, sizes from `alloc-state.json`) is better at the same cost. J2 = 0.8, all cut from one 1,500-multiplet state:

| Ranking | Cost (Tflop) | Energy |
|---|---:|---:|
| total weight (block2's default) | 1,957 | -0.5055039827 |
| per state | 1,861 | -0.5055059250 |
| per state, sizes chosen for 2,070 | 1,975 | -0.5055106370 |

**Interruption.** The first pair at J2 = 0.8 was stopped in its second run, because the index checkout it read from was updated under it. Its first run had passed at the same energy. The pair above ran from a frozen copy.

**Decision.** Both improve on the best open entries and go in as new entries; the older ones stay open. The unmodified verifier hasn't run on these files, which are inside its default limits. About 4.5e-5 per site (J2 = 0.8) is lost in the cut and can't be recovered under the present limit. The 10x10 entries were cut with the default ranking, so a new cut there might gain up to about 1e-5; untested.
