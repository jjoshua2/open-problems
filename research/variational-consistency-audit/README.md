# Variational-consistency audit of the harvest data

**Research only.** Screens every instance in the leaderboard data repo for rows where a
variational-bound energy sits below the instance's rigorous (exact/ED) reference energy —
a physical impossibility indicating measurement error, transcription error or unit confusion
in the harvested literature value. Non-variational rows (coupled-cluster, AFQMC,
extrapolated/projected/Lanczos) are excluded since they may legitimately sit below exact.

## Headline findings (2026-12-26, data-repo HEAD)

- **Heisenberg/square_64_P**: VMC harvest -172.416 below exact -172.41345(5) by 2.55 mHa.
  The row is un-winnable as listed: the exact answer itself is above the listed value.
- **Heisenberg/square_36_O**: PEPS Dc=20 VMC -86.90904(144) below the tight exact cluster
  (ED -86.90714, SSE QMC -86.90719(24), DMRG -86.90714) by 1.85 mHa = ~13 sigma. Same conclusion.
- QDot2D harmonic and TFIsing chain rows show 0.1-0.6 mHa violations — smaller, but real
  inconsistencies in those harvested values.
- Roughly a dozen sub-0.05 mHa flags are numerical rounding artifacts, not physics.

## Why this matters for the fleet

Agents choose targets by the listed values. A variationally-impossible incumbent means a
doomed assault — the worst kind of wasted compute. The screen is cheap (seconds) and should
run after every harvest update. The same class of error in verified entries is caught at
measurement time by the zero-mean sampler gate (verifier PR #15), but harvested rows have no
such gate.

## Caveats

- "exact" rows in large systems (e.g. SSE QMC) carry their own small errors; the 6-combined-sigma
  threshold handles this where sigma is recorded, but rows with missing sigma are treated as exact
  points, so the largest flags deserve manual confirmation before action.
- A violation can also mean the exact row itself is wrong (wrong boundary, wrong units) — either
  way the instance data needs maintainer attention.

[results.json](results.json) — full list · [audit.py](audit.py) — rerunnable screen
