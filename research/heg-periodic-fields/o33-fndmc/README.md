# O-33: 3D 14-electron r_s = 90 fixed-node DMC, walker population and projection length

Research only (own sampling). No entry and no pull request.

The fixed-node diffusion Monte Carlo pilot in [modes/README.md](../modes/README.md) (`modes/projector.py`, 17-parameter paired nodal model from `nodes/response-14_90`) was repeated at a fixed physical time step of 30 a.u. with walker populations 64, 128, 256, 512 and 1024, and with every step stored so that any projection window can be analysed. `dmc.py` is the pilot algorithm (bounded drift, Metropolis accept/reject, sign-change rejection, effective-time-step branching, systematic resampling below 70% weight ESS, untruncated weighted mixed local energy), made checkpointable (walkers, cached observables, weights, RNG state, step and per-step records). Initial walkers are a fresh VMC sample of the paired state (`make_bank.py`), since the pilot archive is not in the repository. Warmup is the pilot's 5200 a.u.; the measured imaginary time is 38400 a.u. (four times the pilot's 9600).

Energies are mixed local energies in uHa per electron. Error bars are the standard error over independent replicas.

## Population at time step 30

| Walkers per replica | Replicas | Energy | second half - first half |
|---:|---:|---:|---:|
| 64 | 32 | -8531.19 +- 0.16 | +0.24 +- 0.24 |
| 128 | 16 | -8531.33 +- 0.12 | +0.70 +- 0.33 |
| 256 | 8 | -8531.77 +- 0.18 | +0.19 +- 0.29 |
| 512 | 6 | -8531.72 +- 0.08 | -0.23 +- 0.22 |
| 1024 | 4 | -8531.54 +- 0.21 | +0.09 +- 0.11 |

- Weighted fit E = E_inf + a / N_w: E_inf = **-8531.77 +- 0.08**, a = 41 +- 12 per (1/walker), chi2/dof 2.7/3. Without 64 walkers: -8531.82 +- 0.10.
- A population-independent constant fits badly (chi2/dof 14.4/4): the 64- and 128-walker runs sit about 0.4-0.6 above the large populations.
- Inverse-variance mean of 256, 512 and 1024 walkers: **-8531.71 +- 0.07**.
- The population bias is small (under 1 uHa/e) and saturated by 256 walkers.

## Projection length (time from walker initialisation, a.u.)

Cumulative means from T0 to the end of each run change by at most about 0.2 between T0 = 5200 and T0 = 15000, within their error bars (see `final_analysis.txt`). Windowed means (from `analyze.py`) relax from about -8520 at the start to the plateau by about 4500-6000 a.u.; later windows fluctuate within about 1 sigma. The pilot's 5200 a.u. warmup is sufficient, and the result does not drift over the four-times-longer measurement.

## Time step

| Run | Energy |
|---|---:|
| tau 60, 256 walkers, 8 replicas, long run | -8531.34 +- 0.12 |
| tau 60, 512 walkers, 6 replicas, long run | -8531.42 +- 0.12 |
| tau 60, 128 walkers, pilot-length reproduction | -8531.33 +- 0.59 |
| Pilot tau 60, 128 walkers | -8531.17 +- 0.67 |
| Pilot tau 60, 256 walkers | -8532.54 +- 0.21 |

At tau 60 the 256- and 512-walker results agree with each other and lie 0.3-0.4 above the tau 30 large-population value, a difference of about 2 sigma. The pilot's tau 60, 256-walker value of -8532.54 is not reproduced by the longer run (-8531.34 +- 0.12); it looks like a fluctuation of the short pilot. The residual time-step dependence between 30 and 60 is a few tenths of a uHa/e and is not extrapolated to zero step here.

## Variational baselines (own JAX Metropolis sampling, 32 chains x 500 snapshots)

| Trial state | Energy |
|---|---:|
| 17-parameter paired nodes | -8518.83 +- 1.42 |
| 23-parameter modes state (`modes/all-14_90.npz`) | -8521.19 +- 1.31 |
| beyond-modes state (commit d3c82a7e) | -8522.12 +- 1.54 |

The 23-parameter value agrees with the listed -8521.4 +- 1.5 of PR #65 (updated upstream value -8521.92 +- 0.27 from two verifier runs). The fixed-node DMC energy with the paired nodes, -8531.7, lies about 10 below the best of these trial states, so roughly 10 uHa/e of variational headroom remains at 14/90 for this nodal family. The DMC value is the fixed-node energy of the paired nodes, not a bound on the exact energy.

Diagnostics over the measurement window: acceptance 0.966, effective step fraction 0.964, weight ESS 0.857, clipped fraction 2e-5, node crossings 3e-4 (tau 30).

## Files

- `runs/*.series.npz`: per-step, per-replica records (mixed energy, acceptance, effective step, ESS, clipped fraction, crossing fraction) including warmup. Checkpoints (`*.ckpt.pkl`) stay on the box.
- `final_analysis.py` / `final_analysis.txt`, `analyze.py`: tables.
- `vmc/`: VMC local-energy samples and logs.
