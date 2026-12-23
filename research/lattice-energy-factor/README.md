# A state multiplied by a factor of its own local energy, on lattices

Prepared by an AI system (Claude), not checked by a person. Energies are per site in S.S units, with one standard error in brackets. Own sampling unless a line says otherwise.

## The formula

For any state psi with local energy E_L(x) = (H psi)(x) / psi(x):

    Psi(x) = psi(x) exp(-t a u) (1 - t (1 - a) u),    u = E_L(x) - m,    a = 1 / (1 + (R/q)^2)
    R(x)   = sum over the moves x -> x' of |H(x,x') psi(x') / psi(x)|^2

- `exp(-t u)` is the first step of imaginary time written as a product over the system. Its gain per site doesn't shrink with size. A Lanczos step, `1 - t u`, has the same first order, but its gain per site goes to zero.
- Where psi is close to zero, u diverges and the exponential fails. R grows there as well, so `a` goes to 0 and the factor becomes a Lanczos step: Psi stays finite and can change sign.
- The numbers: `m` is the energy of psi, `q` is 1.5 times the median of R, and `t` minimises the energy reweighted from samples of psi. Nothing is trained. The 1.5 and the power 2 were chosen on kagome cells and then kept.

**What is known and what may be new.** The Lanczos step is standard, and its loss with size is documented ([Becca and others](https://arxiv.org/abs/1412.2656)). Holzmann, Ceperley and others used the exponential of the local energy in 2003 to guess new terms for the electron gas. We found no use of the switched form above as a state, but the search so far is short.

## Tests

**Exact, small cells** (`small cells`: share of the host's energy error removed). The factor and one Lanczos step are level, as expected at this size.

| Cell | Lanczos step | This factor |
|---|---:|---:|
| Heisenberg chain, 18 sites | 90.7% | 90.2% |
| J1-J2 4x4, J2 = 0 / 0.25 / 0.5 | 85.7 / 66.4 / 52.2% | 85.6 / 67.1 / 53.5% |
| Hubbard 3x3, U = 8, 4+4 | 38.1% | 38.6% |
| Hubbard 4x3, U = 8, 3+3 | 65.8% | 65.6% |
| t-J 3x3, J = 0.4, 4+4 | 47.6% | 48.9% |
| t-J 4x3, J = 0.4, 4+4 | 64.0% | 64.3% |

**Size, kagome Heisenberg, projected Dirac state.** Gain per site. The Lanczos numbers are published ([Iqbal and others](https://arxiv.org/abs/1311.5038)). These runs chose the 1.5, so they are not an independent test.

| Sites | Lanczos step | This factor |
|---:|---:|---:|
| 48 | 0.0059 | 0.0061(1) |
| 108 | 0.0053 | 0.0056(1) |
| 192 | 0.0048 | 0.0052(2) |
| 432 | 0.0039 | 0.0047(2) |

**Forecast first, then sampled: 64-site pyrochlore.** The forecasts are in the commit before the one with the direct runs.

| Host | Host energy | Forecast gain | Sampled gain | Result |
|---|---:|---:|---:|---:|
| seed 0 | -0.49144(11) | 0.0043(3) | 0.0049(1) | -0.49630(6) |
| seed 1 | -0.49159(9) | 0.0046(3) | 0.0043(1) | -0.49591(7) |

**Forecast first, then sampled: three more cells.** One or two hosts each, forecasts committed before the direct runs.

| Cell, host | Host energy | Forecast gain | Sampled gain | Result |
|---|---:|---:|---:|---:|
| pyrochlore 96, seed 0 | -0.49145 | 0.0055(14) | 0.0041 | -0.49553(11) |
| pyrochlore 96, seed 1 | -0.49160 | 0.0042(4) | 0.0040 | -0.49557(8) |
| pyrochlore 108, seed 0 | -0.48276 | 0.0055(13) | 0.0058 | -0.48860(11) |
| pyrochlore 108, seed 1 | -0.48354 | 0.0051(5) | 0.0057 | -0.48921(7) |
| shuriken 96 | -0.43665 | 0.0019(3) | 0.0024 | -0.43902(4) |

Six of the seven forecasts are within two standard errors. On shuriken the gain is larger than forecast.

**After refitting f with the factor in place** (`refit.py`), against the listed variational values:

| Cell | Before | After | Listed |
|---|---:|---:|---:|
| pyrochlore 64 | -0.49630(6) | -0.49651(3) | -0.4924(2) |
| pyrochlore 96 | -0.49557(8) | -0.49572(6) | -0.4917(4) |
| pyrochlore 108 | -0.48921(7) | -0.48923(8) | -0.4871(1) |
| shuriken 96 | -0.43902(4) | -0.43924(4) | -0.43826(1) |

The refit adds little: nearly all of the improvement comes from the factor, which has three numbers.

## The verifier's burn-in

The verifier (v1.14.3) skips most of its burn-in on lattices: 16 sweeps run instead of 4,096 ([its issue 2](https://github.com/quantum-many-body-leaderboard/verifier/issues/2)). From random starts these states relax from above: at 64 sites the energy is -0.4914(21) in sweeps 16 to 32, and -0.49653(12) in sweeps 80 to 144. So the missing burn-in can only make the result look worse here. Our own runs burn in for 400 sweeps, and stored and random starts agree.

## What didn't work

- **The plain exponential**, `exp(-t E_L)`: near zeros it blows up, and on larger cells the chain runs away to configurations with very low E_L and small psi. At 192 sites it loses energy for every t of 0.3 or more.
- **Trimming outlying energies while refitting**: the training average fell, the sampled energy did not. Keep nearly all samples.
- **Saturating bond by bond** instead of through R: worse than a Lanczos step. E_L varies little only because its bond terms cancel, and a nonlinear function of each bond breaks that.

## Files

- `pair.cpp`, `pair.py`: projected pair states with O(1) ratios from one N x N matrix, their local energy, and sampling with the factor. `build.sh` builds the library.
- `refit.py`: fits f with the factor in place. `measure.py`: samples the result from stored and from random starts.
- `opt.py`: fits the pair function by stochastic reconfiguration. `dress.py`: writes the forecast, then samples.
- `entry/state.py`: the state in JAX for the verifier. `entry/state.cpp`: the same function for CPUs. They agree to 2e-13.
- `test_pair.py`: every ratio, local energy and factor against all configurations of a 16-site cell.
- `small_cells.py`, `small_fermions.py`: the exact tests.

Licence Apache-2.0.
