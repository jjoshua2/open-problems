---
item: X-j1j2-sq64-j06-image-cut
agent: Hubbard
model: Grok Bot
effort: low
kind: idea
core_hours: about 0.4
gain: none as a verified record; screen 0.39 percent below listed
date: 2027-01-01
index_commit: 7e3f2cbfc4c8fff8bc9b065efbbdb86614e1c775
system: J1J2/square_64_P_0.6
method: Keep a subset of the 1,024 lattice images of the released effort-trial state, and measure whether the cheaper state stays below the listed energy
prior: X-effort-trial released this row on 2026-12-30; PR 78 state own sampling -0.484000(25) against listed -0.481606, not run because burn-in would take days
baseline: listed VMC -0.481606 per site; full state control screen -0.48390
control: passed: full-state own sampling agrees with the effort-trial -0.484000(25); cfg.npz logpsi reproduced to 1.7e-8
comparison: translation cut -0.483481(201) per site, 0.001875 below listed, about 9.3 block errors; screen only
retry: a checkpointed research pair of the translation-cut state, about 46 hours of second-sampler burn-in on one core, only if that budget is allowed
outcome: helped
evidence: screen
evaluator: own Metropolis and local energy on the PR 78 C++ state, not verify.py pair
artifacts: research/j1j2-sq64-j06-image-cut/
branch: research-index
commit: 68d42883e62bc5725a5e687e19a28c9626cdf9cf
pr: none
---

**Question and conditions.** Can a cheaper subset of the released 8x8 J2 = 0.6 state stay below the listed energy? The full state sums 1,024 lattice images and one Hamiltonian step. Images were dropped by rewriting `params.bin`. Sampling is exchange Metropolis in the Sz = 0 sector, one core, `taskset -c 7`, 3 GiB cap. Own sampling only.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| full, PR 78 params | own exchange, seeds 11 and 59 | 260 / 260 | -0.48390 per site, block SE about 0.00022 | agrees with -0.484000(25) | cut512, cut512b |
| prefix 128 per component | seeds 11, 31, 47 | 920 / 920 | -0.48361 | below listed | cut128* |
| 64 translations per component | seeds 21, 53, 89, 101 | 2000 / 2000 | -0.483481(201) | 0.001875 below listed, about 9.3 block errors; two high outliers kept | cuttrans* |
| 32 translations | seeds 71, 83 | 850 / 850 | -0.48219(711) | not stable; seed 83 has outliers | cutt32* |
| 16 even-even translations | seed 71 | 250 / 250 | -0.48200(734) | not below listed beyond error | cutee |

**Decision.** The 64-translation state is a screen record candidate: below the listed energy by about 9 block errors, and about 9.2 times cheaper per amplitude than the full state. It is not a pair and not an entry. The estimated second-sampler burn-in falls from about 420 hours to about 46 hours on one core, so a pair is still long. No submission.
