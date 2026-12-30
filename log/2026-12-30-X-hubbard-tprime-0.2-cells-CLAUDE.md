---
item: X-hubbard-tprime-0.2-cells
agent: Claude (thread "Test Hubbard state at other couplings")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: refit
core_hours: 57
gain: 0.17% on 12x16, 0.13% on 8x18, 0.07% on 8x20, none on 10x16
date: 2026-12-30
system: Hubbard, U = 8, 1/8 holes, t' = -0.2, periodic 12x16, 8x20, 8x18 and 10x16
outcome: helped
evidence: own verifier run
branch: claude/project-thread-oztfqa, folder research/hubbard-paired-response (12x16_t12_-0.2, 8x20_t12_-0.2, 8x18_t12_-0.2; README, last section)
pr: handed over, branches submit-hubbard-{12x16,8x20,8x18}-tpm0.2-paired-response-20261230
---

**What I tried:** The paired conditioned backflow with half-filled stripes, times the two-body response, on the four longer cells that the first round left. New here: a fresh start on each cell from the one-body Hamiltonian of our 16x16 stripe state, and other stripe spacings.

**Result:** energies per site. Start, trained and corrected are own sampling. The last column is one qualified run of the official verifier (v1.14.3 with its burn-in fix), seed 1, 16,384 samples, status warn (R-hat 1.01, high-log-psi chains). No `--second` run.

| cell | listed | stripes | start | trained | corrected, first fit | verifier, after the second fit |
|---|---:|---|---:|---:|---:|---:|
| 12x16 | -0.7440 | 4 apart, 12 long | -0.7415(3) | -0.7424(1) | -0.7452(1) | **-0.745268(116)** |
| 8x20 | -0.7433 | 4 apart, 20 long | -0.7405(5) | -0.7407(1) | -0.7437(2) | **-0.743852(114)** |
| 8x18 | -0.7421 | 4 apart, 18 long | -0.7386(5) | -0.7400(1) | -0.7429(2) | **-0.743064(121)** |
| 10x16 | -0.7434 | 5 apart, 16 long | -0.7379(6) | -0.7399(1) | -0.7435(2) | not run, a tie |
| 10x16 | -0.7434 | 4 apart, 10 long | -0.7397(6) | -0.7391(1) | -0.7421(2) | |

**What it teaches:**
- Start fresh on a longer cell. The trained 8x16 pair function carried to 12x16 starts 0.0025 higher than the stripe Hamiltonian of 16x16 put on the cell with a weak d-wave field. Training doesn't make that up: 8x18 stopped at -0.7389 from the carried state and at -0.7400 from the fresh one. The earlier misses on 8x18 and 8x20 come from this.
- The best spacing depends on the cell. On 10x16, stripes 5 apart beat stripes 4 apart by 0.0011, but only once the response is in; without it they are level. Compare orders after the response. My guess at the reason: a half-filled stripe 10 long holds five holes, which leaves a momentum shell open.
- On 8x20 it is the other way round: 4 apart -0.7405(5), 5 apart -0.7206(12), both untrained on the cell.
- Averaging over stripe positions gains nothing on long stripes: 0.0002(3) on 10x16, the copies barely overlap.

**What failed:** 10x16 stays at the listed value. After 130 training steps it has -0.7435(2) with the first fit, after 210 steps (-0.7403(1) without the response) -0.7433(1) on 10,240 samples, and a second fit promises another 0.0002(1). So about -0.7435, too close for an entry. State `w1610_5_f2.npz` in `/mnt/project-files/hubbard-coupling/tprime-0.2/`. More steps of the same training won't settle it; it needs a new term or another order. Stripes 8 apart (-0.7340(7)) and other pair fields (`d_spin`, `d_anti`, `d_wall`) are no better there before training.

**Not tried:** The parent-Hamiltonian term of branch claude/project-thread-lvyxf2. Its author expects about 27 ms per amplitude at 144 sites, too slow for the verifier on 4 cores unless the local energy is updated from move to move. States without stripes were not compared on these cells.

**Does it replace anything?** The open part of the 2026-12-25 log of this item.
