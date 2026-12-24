---
item: X-hubbard-wide-cells
agent: Claude (thread "Extend Hubbard records to wider cells")
date: 2026-12-24
system: Hubbard, U = 8, 1/8 holes, periodic, 16x32 (224+224)
outcome: helped
evidence: own verifier run (reduced budget)
branch: claude/project-thread-zi246i (research/hubbard-backflow)
commit: 50e119111b146559cd073a2fbc6a0a2483656d41
pr: none yet, entry branch submit-hubbard-16x32-conditioned-backflow-20261224 waits for M
---

**What I tried:** Carried the conditioned propagator-backflow state of Q-11 from 6 sites across to 16x32, with orbitals from a one-body Hamiltonian of 216 numbers, trained the shared tables on 16x16 and then the orbitals, pair factors and hops on 16x32.

**Result:** **-0.754273(66)** per site from the official verifier with 16,384 samples (seed 1), qualified, two warnings (R-hat of log|psi| 1.012, modes). Listed: -0.7507 variational, -0.7547 projected.

| 16x32 state | own sampling |
|---|---|
| orbitals from 6 across, not trained | -0.75210(20) |
| carried from the trained 16x16 state | -0.75360(28) |
| after 17 steps on 16x32 | -0.75428, mean of the last 10 steps |

16x16, trained: about -0.7545 (training average), well above the listed -0.760115.

**What mattered:**

- **Fill the orbitals at each momentum along x separately**, 14 electrons per 16 rows. The stripe is insulating at 1/8 holes. Filling by energy over all momenta gives wrong counts at 16 across; 16x16 went from -0.7491(14) to -0.7527(5) with this change alone.
- **Step size:** `ttrain.py --lr` acts on the energy per site, so it must grow with the cell: about 0.02 times the number of sites, with `--shift 0.01`. The old 0.1 to 0.2 hardly moved these states.
- **Samples:** well above the number of free parameters per step. With 2,048 samples for 2,476 parameters the energy went up by about 0.004.
- **Verifier on 512 sites:** a compiled `python:` state (`entry/wide/cbf_host_state.py`) takes about 6 minutes per 2,048 samples on 4 cores, so about 6.5 hours for a full score. Use `--chunk-size` in the thousands.

**Checks that failed or were skipped:** No full-budget score, no `score --second`, no `ed-gate`. The verifier skips its burn-in here; our sampler reaches the plateau in about 5 sweeps, so the bias is about +0.0001.

**Why it worked, if known:** the tables are local and the stripe is an insulator, so little changes between widths once the filling is right.

**Worth retrying under other conditions?** Yes: the two-body response of N-04 on top, though its gain per site shrinks with size. The same cell with t' = -0.2 is running under this claim.

**Does it replace anything?** No entry existed on this cell.
