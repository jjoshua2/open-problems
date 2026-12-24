# O-09: structural-feature sweeps of the motion/amplitude mixed difference

Backlog item O-09 (source: [HEG2D-mixed/REPLAY.md](../HEG2D-mixed/REPLAY.md) at f97efaf): hold size, density,
fractional nodes and sampler fixed and vary one structural feature of the starting state at a time, recording the
motion/amplitude slope. All numbers are internal CPU reweighted estimates on archived/regenerated draws. No verifier run.

## Setup

- Cells: the 26-electron balanced neural trials at rs 30, 40 and 50 from [HEG2D-response](../HEG2D-response).
  The "Jastrow strength" already partly done is the capped-term strength alpha (0, .25, .5, .75, 1) of
  HEG2D-response, sampled at the midpoint alpha = 1/2 (24 chains x 120 draws, seeds 2301710 + 100 rs).
- Draws: the original position files are not committed. `../HEG2D-response/redraw.py` regenerates them from the
  recorded seeds; probes and rates agree with `archive/n{rs}.npz` to 1.4e-14, and recomputed response arrays agree
  with `archive/n{rs}_{j}.npz` to 3e-11.
- Fixed: N = 26, rs, the fractional Slater nodes and backflow (hence the displacement field and outer map), and the
  sampled distribution (always the midpoint state). Only log-amplitude coefficients of the starting state change.
- Endpoint: the four-to-eight-step mixed difference of HEG2D-response `size.py`,
  I = E(1,1/2) + E(1/2,1) - E(1,1) - E(1/2,1/2), with M, A, G in the same convention, on the second half of the
  chains (size.py convention). Errors: paired chain-deletion jackknife. "Motion/amplitude slope" is read as the
  local derivative of I with respect to the feature at the reference state.
- Features (p = the Fourier Jastrow coefficients of the starting state, shells |n|^2 = 1,2,4,5,8,9,10,13):
  - strength: alpha, the capped-term strength (reproduction of the existing sweep).
  - charge: p[0], lowest charge shell |n|^2 = 1.
  - spin: p[8], lowest spin shell |n|^2 = 1.
  - allcharge: all eight charge shells p[0:8] scaled by one factor.
  - allspin: all eight spin shells p[8:16] scaled by one factor.
- Reweighting: each arm is Psi_start(x) exp(b A(x)) / |map|, so the change of the starting log amplitude
  (d p_s) * sum_{k in shell s} (|rho_k|^2 - N) is added to every arm and to the base. Checked against direct
  wave-function evaluations (agreement 3e-12).
- Common footing: sigma_f = standard deviation over the sampled draws of the starting log|psi| change per unit
  feature. Slopes are also given per unit sigma_f.
- Optimal outer coefficients: the constrained quadratic response solve of HEG2D-response `response.solve` at full
  duration, fitted on the first half of chains (analyze.py convention).

## Reproduce

~~~bash
cd ../HEG2D-response && bash ../HEG2D-hierarchy/compile.sh
python redraw.py 30; python redraw.py 40; python redraw.py 50     # ~40 s each
cd ../HEG2D-o09 && ./run_all.sh                                   # ~20 min, checkpoints in ckpt/
python o09report.py strength charge spin allcharge allspin > tables.txt
python slopes.py; python normalized.py > normalized.txt; python robust.py > robust.txt
~~~

`sweep.py` checkpoints every variant to `ckpt/<feature>_<rs>.npz` and skips finished variants on restart
(ckpt and draws are not committed; both are reproducible).

## Files

- `tables.txt`: M, A, G, I, base energy, paired differences, ESS and optimal coefficients for every variant.
- `normalized.txt`, `normalized.json`: local slopes, raw and per sigma.
- `slopes.json`: central and wide finite-difference slopes.
- `robust.txt`, `robust.json`: slopes on all chains, first half, uniform and compressed start groups.
- `report_*.json`: full numerical tables.
