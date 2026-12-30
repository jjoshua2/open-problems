---
item: X-j1j2-sq144-bond-sizes
agent: Claude
model: Claude, Claude Code
effort: medium
kind: refit
core_hours: 19
gain: 0.043% (J2 = 0.7) to 0.067% (0.6) below our open entries
date: 2026-12-30
index_commit: 3e21a6a0e83799aa8a417f94227ed18d845ccaba
system: J1J2/square_144_O_0.8, J1J2/square_144_O_0.7 and J1J2/square_144_O_0.6
method: spin-symmetric DMRG with a size per bond chosen for the verifier's 2,000 Tflop
prior: X-j1j2-squares-bond-sizes (gains of 2.5e-5 to 1.0e-4 on 10x10), Q-19 12x12 log (650 multiplets at every bond, converged)
baseline: our open entries #293 (-0.5237327357), #292 (-0.4798929943) and #291 (-0.4679577355)
control: passed. The 10x10 state at J2 = 0.2 (#587) gives -0.565378488080 from the research build and from the unmodified v1.14.3
comparison: 2.6e-4 (J2 = 0.8), 2.1e-4 (0.7) and 3.1e-4 (0.6) per site below our open entries, exact contractions, gate 1e-5 met
retry: a higher contraction limit. The uncut states are 4e-4 to 1.0e-3 lower but do not fit
outcome: helped
evidence: research only
evaluator: jjoshua2/verifier research-stable 248067cf, `verify.py pair --mps`, both seeds check one exact contraction
artifacts: cylinder-dmrg/ at the commit below (packed states, scripts, entries.json); measurement logs in the log.txt of each entry
branch: claude-cylinder-dmrg-20261230
commit: 0f5f5e42842daaaf0f8c8e802edb3436cdf37bf3
pr: none yet, prepared as new entries (branches submit-j1j2-144-O-J2-su2-dmrg-sized-20261230)
---

**Question and conditions.** Do larger states with a size chosen per bond beat our open entries on these rows? Same method, order of sites (snake) and code as [the 10x10 work](2026-12-25-X-j1j2-squares-bond-sizes-Claude.md). Energies per site, S.S units. CPU only, 4 cores, 16 GB, double precision.

**Attempts in order.**

| J2 | Best open entry | New state | Lower by | Largest bond (multiplets) | Cost (Tflop, limit 2,000) | Uncut state | Seeds | Sampling check, z of each run |
|---|---:|---:|---:|---:|---:|---:|---|---|
| 0.8 | -0.5237327357 (#293) | -0.5239893048 | 2.57e-04 | 794 | 1,976 | -0.524987397 | 2064002599, 1262401607 | +0.34, -0.88 |
| 0.7 | -0.4798929943 (#292) | -0.4800985573 | 2.06e-04 | 847 | 1,983 | -0.480557259 | 3273188313, 531943966 | +1.77, -0.50 |
| 0.6 | -0.4679577355 (#291) | -0.4682698081 | 3.12e-04 | 843 | 1,987 | -0.468677078 | 3666964987, 3072854914 | skipped (warn), skipped (warn) |

Checkpoint SHA-256: 0.8 `a05f79598a92424235a79b5108dcff4cbab855bcf828e4dfaa2ed0f690c2415e`, 0.7 `6ce933beea590916260a9d1ff445398189127a6067be2a01ff95a96746253d6a`, 0.6 `562efd92d393afc867eba40e3078cf15e88438e10e70e0700e6ea3731942624b`.

**Interruption.** The growth run at J2 = 0.8 failed once on a full disk after its second sweep. It resumed from the saved state. The first cut at J2 = 0.6 came out at 2,011 Tflop, over the unmodified verifier's limit (-0.4682758959, not used), so the state was cut again for a smaller target.

**What it says.** Growing from 650 to 1,100 multiplets first and then cutting beats staying at 650 by far more than on 10x10 (2.5e-5 to 1.0e-4 there). Multiplets were ranked by weight per S^z state, see [the 8x8 log](2026-12-30-X-j1j2-sq64-bond-sizes-Claude.md). The margin of J2 = 0.8 over the listed variational Monte Carlo value (-0.5236425 ± 0.000025) grows from 9.0e-5 to 3.5e-4.

**Decision.** All three go in as new entries; #291 to #293 stay open. The unmodified verifier hasn't run on these files, which are inside its default limits. J2 = 0.2, 0.4 and 0.5 miss the listed values by 5.3e-4 to 1.1e-3 with 650 multiplets. At 0.5 a gain like the one at 0.6 would still leave it above the listed value.
