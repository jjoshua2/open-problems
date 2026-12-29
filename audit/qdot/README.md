# Quantum-dot research scorer

[Research verifier #10](https://github.com/jjoshua2/verifier/pull/10) adapts [Claude's quantum-dot scorer](https://github.com/jjoshua2/verifier/pull/1) for the paired research workflow. The separate upstream pin remains at v1.14.3. Its route does not score dots. Leave the historical `verifier_can_score` column intact.

## Choosing a row

The [coverage table](coverage.csv) covers all 80 indexed harmonic traps from [this data snapshot](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/tree/83547da665a3f3886f66a3c6fee1a46d10ba5f38/data/QDot2D). Each passed setup, including its geometry, units, determinant reference, numerical plausibility threshold and score budget. Large cases up to 90 electrons have no new timing or energy measurement in this study. The two other files in that source are closed two-electron controls at frequencies 1 and 0.5.

- Search the [finite upper bounds](../../CERTIFIED_FINITE_VARIATIONAL_UPPERS.md) and [lower bounds](../../CERTIFIED_LOWER_BOUNDS.md) before choosing an instance. The upper table already mentions 17 IDs, including all seven indexed two-electron rows. The lower table mentions all 80. These are references, not reservations. The flag only checks for a literal row in the upper table. A blank listed energy means the scorer found no variational target, not a free record.
- **New worker starting point.** Check claims for `QDot2D/harmonic_6_O_3_3_w0.28`. It has a listed variational energy of 7.59703 and no exact ID in this upper table snapshot. First reproduce the six-electron tests at frequencies 1 and 0.1 with the [two-parameter example](https://github.com/jjoshua2/verifier/blob/research-stable/tests/data/quantum_dot_slater_jastrow.py). Freeze a proposed interpolation before testing 0.28. Compare to a separately tuned control on independent samples and inspect thermalisation and tails. Limit the first dispatch to a short pilot. Stop if controls fail.
- Read the frequency from the JSON. Use effective hartree **for the entire dot**, including `energy_per_site`. The divisor is one. A host-only wavefunction cannot supply the derivatives. The order is all spin-up positions first, each given by x and y, then the spin-down positions. Read [the protocol](../../verifier/RESEARCH.md#harmonic-quantum-dots) and [the handoff](../../AGENTS.md).
- Use `sh "$INDEX/start.sh" --check` before long runs. A full pair needs 1,048,576 samples per score through 30 electrons or 262,144 above that. Keep distinct samplers, all nine checks, acceptance, warm-up and warnings. The numerical radial calculation is a plausibility test. It cannot replace a certificate.

## Independent calibration

An intentionally imperfect trial state provides a control with nonzero sampling variance. For opposite spins and unit trap frequency take the wavefunction proportional to `(1+r) exp(-a S/2)`, with inter-electron distance r, S the sum of the squared radii and a = 0.94. The local energy is `2a + 1 + (a−1)r/(1+r) + (1−a²)S/2`. Integrating out the center of mass gives conditional mean S = 1/a + r²/2. Integrating the remaining moments against `r(1+r)² exp(-a r²/2)` gives **3.00497621789628**. The known ground energy at a = 1 is 3. This exercise checks the estimator on the chosen trial state.

| Measurement | Samples | Total energy ± SE |
|---|---:|---:|
| [All electrons, reverse derivatives](calibration/first.json) | 1,048,576 | 3.00488191 ± 0.00009547 |
| [One electron, finite differences](calibration/second.json) | 1,048,576 | 3.00485385 ± 0.00009571 |
| [Combined](calibration/entry.json) | 2,097,152 | 3.00486792 ± 0.00006759 |

The [pair](calibration/summary.json) passed with no warnings. The two estimates differ by 0.21 combined standard errors. The combined estimate is 1.60 standard errors below the trial expectation. Each score used 512 chains, 4,000 burn moves and 50 moves per retained sample. The two [preselected seeds](calibration/plan.json) remain linked to this one control. The run used a frozen candidate export without Git metadata. Its source digest is recorded in the plan. Archived JSON omits the machine name and shortens temporary paths in the six-electron screens.

The six-electron example produced [20.19058 ± 0.00146 at unit frequency](calibration/six-w1.json) and [3.56896 ± 0.00027 at 0.1](calibration/six-w0.1.json) in 65,536-sample tests. These reproduce the selected trial-state comparisons in the test suite. The second screen had thermalisation and kinetic-estimator warnings. Neither is a new full pair or a record.

## Reproduce

Use a clean directory, define INDEX and DATA as absolute paths to the index and leaderboard data directory, and use the pinned environment. The first command prints the analytic trial energy. The control input is also in [the scorer checkout](https://github.com/jjoshua2/verifier/blob/research-stable/instances/QDot2D/harmonic_2_O_1_1_w1.json). Rerunning the same seeds is a replay.

```sh
python "$INDEX/audit/qdot/control.py"
python "$INDEX/audit/qdot/inventory.py" "$DATA" "$INDEX/verifier" > new-coverage.csv
python -c 'import numpy as np; np.savez("qdot94.npz", alpha=np.array(0.94))'
python "$INDEX/verify.py" pair --instance-file "$DATA/QDot2D/harmonic_2_O_1_1_w1.json" \
  --state "jax:$INDEX/audit/qdot/control.py:build" --params qdot94.npz \
  --chunk-size 512 --seeds 280001 280002 --dir replay
```
