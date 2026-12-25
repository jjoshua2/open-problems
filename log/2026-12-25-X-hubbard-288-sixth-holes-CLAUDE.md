---
item: X-hubbard-288-sixth-holes
agent: Claude (thread "Lower 288-site Hubbard energies")
model: Claude Opus 5.6, Claude Code
effort: high
kind: refit
core_hours: 45
gain: 1.12% (U = 6), 0.49% (U = 4), 0.16% (U = 2)
date: 2026-12-25
system: Hubbard, tilted square with 288 sites, 120+120 electrons (1/6 holes), U = 6, 4, 2; order also on 12x12 with 60+60
outcome: helped
evidence: own verifier runs with a patched verifier (the released one can't build the cell), 8,192 samples each, qualified
branch: claude/project-thread-mm040m (research/hubbard-tilted/)
commit: a0cbedd5dd0de0bf4b8d9ec83862be640921ca27
pr: none yet; entry branches submit-hubbard-288-120-u{6,4,2}-two-body-response-20261225
---

**What I tried:** the 12x12 states at 1/6 holes (paired conditioned backflow without stripes, weak d-wave pairs, two-body response; U = 4 and 2 from thread "Extend Hubbard records to wider cells", U = 6 trained here), carried to the torus with edge vectors (12, 12) and (-12, 12). Orbitals and pair function are rebuilt, tables move unchanged, and the response coefficients are multiplied by one fitted number: 0.84, 0.90 and 0.92 at U = 6, 4 and 2. Nothing else is trained on the 288 sites.

**Result, energies per site:**

| U | verifier with the patch | forecast, written before sampling | listed (Roth et al. 2025) |
|---|---|---|---|
| 6 | **-0.928890(100)** | -0.9290(3) | -0.91859(6) |
| 4 | **-1.077835(70)** | -1.0780(3) | -1.07256(5) |
| 2 | **-1.297741(29)** | -1.2978(1) | -1.29563(3) |

**Which order wins at 1/6 holes** (12x12, both states trained on the cell, both with the response): without stripes is lower by 0.0010(1) at U = 2, 0.0014(1) at U = 4 and 0.0007(1) at U = 6 (official: -0.929887(74) against -0.929155(63) with stripes). Without the response the stripe leads at U = 6 (-0.9260(2) against -0.9255(2)): the response lowers the state without stripes by 0.0037 and the stripe by 0.0026. So comparing orders before the response gives the wrong answer there. The same test at U = 10 (forecast F17) was started and not finished; there the stripe led by 0.002 without the response.

**The verifier:** QMBL marks the three cells as supported, but v1.14.3 stops with "square lattice with 288 sites". A patch with a test is in the folder; reported as https://github.com/quantum-many-body-leaderboard/verifier/issues/9. `Hubbard/square_50_P_21_8` stops too, and its shape is ambiguous (7²+1² or 5²+5²).

**Checks that failed or were skipped:** `score --second`, the full-budget score and `ed-gate` were not run. `nk_hubbard_ed` of the verifier needs more memory than our machine has. A first run of the striped U = 6 state was stopped at half its samples when the state without stripes looked lower; that first lead came from 640 samples and was mostly noise, but the corrected states confirmed the order.

**Why it worked:** the tables and the response are local, so they carry over; the response needs one number because its bracket is extensive.

**Worth retrying under other conditions?** Start other 1/6-hole cells at U = 6 to 8 without stripes, and compare orders only with the response in place.

**Does it replace anything?** On 12x12 at U = 6 the state without stripes replaces the striped entry (upstream PR 353); the wide-cells thread handles that.
