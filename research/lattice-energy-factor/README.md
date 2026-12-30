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

**The 96-site shuriken state carried to 216 sites** (`grow.py`, then a short fit): host -0.43723(6), forecast gain 0.0018(3), sampled gain 0.0016(1), result -0.43881(5). The listed value is -0.4376(1). This forecast too was committed first.

**Carried on to 384 sites with no training at all:** host -0.43659(7), forecast gain 0.0015(3), sampled gain 0.0020(1), result -0.43858(6). The listed value is -0.4371(1).

**After refitting f with the factor in place** (`refit.py`), against the listed variational values:

| Cell | Before | After | Listed |
|---|---:|---:|---:|
| pyrochlore 64 | -0.49630(6) | -0.49651(3) | -0.4924(2) |
| pyrochlore 96 | -0.49557(8) | -0.49572(6) | -0.4917(4) |
| pyrochlore 108 | -0.48921(7) | -0.48923(8) | -0.4871(1) |
| shuriken 96 | -0.43902(4) | -0.43924(4) | -0.43826(1) |

The refit adds little: nearly all of the improvement comes from the factor, which has three numbers.

**972 sites with nothing trained** (`kagome_forecast.py`). The projected Dirac state on kagome 18x18 has no free parameters, and the factor's three numbers come from its own samples.

| | Energy per site |
|---|---:|
| Dirac state | -0.42871(8) |
| with the factor, forecast from the Dirac state's samples | -0.4326(4) |
| with the factor, sampled | -0.43218(11) |
| listed variational value | -0.428737(1) |

This is own sampling: 32 chains, 1,920 configurations. The two halves of the run give -0.43240(17) and -0.43195(9), so a longer run should confirm the last digits. At the verifier's settings, the first of its two runs needs about 1.1 billion amplitudes and 30 GB for the stored matrices, more than our 4 cores and 16 GB allow.

**Triangular magnet with J2 = 0.125, nothing trained** (`tri_forecast.py`). The host is the projected Dirac state with fluxes pi and 0. The forecasts were written to disk before sampling, but not committed first.

| Cell | Host | Forecast | Sampled at the same t | Listed |
|---|---:|---:|---:|---:|
| 10x10, t = 0.25 | -0.50142(19) | -0.5077(9) | -0.50865(17) | -0.510721(5) |
| 20x20, t = 0.15 | -0.50198(12) | -0.5066(6) | -0.50722(11) | -0.507056(3) |

At 400 sites the result is level with the listed value, 1.5 standard errors below it. At 100 sites it is above.

**Official verifier (v1.14.3), first-order factor.** The samples come from `entry/fast.cpp`. All finished runs are qualified, with warnings.

| Cell | First sampler | Second sampler | Combined |
|---|---:|---:|---:|
| pyrochlore 64 | -0.496541(51) | -0.496513(53) | -0.496527(37) |
| pyrochlore 96 | -0.495759(43) | -0.495781(45) | -0.495770(31) |
| shuriken 96 | -0.439339(25) | -0.439237(27), repaired burn-in -0.439307(26) | -0.439323(18) |
| pyrochlore 108 | stopped | -0.489306(44) | |
| pyrochlore 192 | not run | -0.495525(27) | |
| pyrochlore 256 | not run | -0.487742(33) | |
| shuriken 216 | not run | -0.438902(19) | |

The two released runs on shuriken 96 differ by 2.8 sigma. With 256 sweeps of working burn-in the second sampler agrees with the first (0.9 sigma), and so does our own long run, -0.43932(1). The missing runs were dropped because the second-order factor is better.

## Second order

The thread on weak magnet records took the factor to second order in imaginary time. `second/` applies it to these cells, with forecasts committed before sampling. It lowers the energy by a further 0.0007 to 0.0014 per site.

| Cell | Forecast | Sampled | Listed |
|---|---:|---:|---:|
| pyrochlore 96 | -0.49695(33) | -0.49653(69) | -0.4917(4) |
| pyrochlore 108 | -0.49130(22) | -0.49095(14) | -0.4871(1) |
| pyrochlore 192 | -0.49683(14) | -0.49668(10) | -0.4915(2) |
| pyrochlore 256 | -0.49019(25) | -0.49045(14) | -0.485584(3) |
| pyrochlore 432 | -0.48905(17) | -0.489068(22) | -0.48851(3) |
| shuriken 96 | -0.43997(11) | -0.44003(4) | -0.43826(1) |
| shuriken 216 | -0.43962(9) | -0.43960(7) | -0.4376(1) |
| shuriken 384 | -0.43939(13) | -0.43913(4) | -0.4371(1) |

Official verifier (v1.14.3), second-order factor. Runs are qualified, with warnings, unless a line says otherwise.

| Cell | First sampler | Second sampler | Combined | Listed |
|---|---:|---:|---:|---:|
| pyrochlore 96 | -0.497191(35) | -0.497172(47) | -0.497184(28) | -0.4917(4) |
| pyrochlore 108 | -0.490967(45) | -0.491000(41) | -0.490985(30) | -0.4871(1) |
| pyrochlore 192 | -0.496672(33) | -0.496640(34) | -0.496657(24) | -0.4915(2) |
| pyrochlore 256 | stopped halfway at -0.490393(28) | -0.490393(21) | | -0.485584(3) |
| shuriken 96 | -0.440004(21) | -0.439952(25) | -0.439982(16) | -0.43826(1) |
| shuriken 216 | -0.439490(19) | -0.439492(17) | -0.439491(13) | -0.4376(1) |
| shuriken 384 | too slow here | -0.438992(33), failed | | -0.4371(1) |

Shuriken 384 failed the thermalisation gate: the verifier skips most of its burn-in, and this cell settles too slowly for that. The tail warnings are stronger than at first order (tail index 1.5 to 2.1 against 2.3 to 2.6), so the error bars are less certain.

The value for 384 sites comes from a run that was stopped early (`second/samples/long_384_partial.npz`): the 20 finished chains of 32, 16 from stored configurations and 4 from random ones.

The value for 432 sites comes from seven runs of 5.3 hours on 2026-12-30 (`second/long.py`, on GitHub's machines). They have 224 chains, half of them from random configurations. The first quarter of each run is left out, which leaves 529,440 samples. Chains from random starts give -0.489053(26), the others -0.489083(24). One random chain sat at a near zero of the pair state (local energy of the pair state about -1e6) for its first 673 samples, all inside the part left out. `second/check_energy.py` gets the sampler's local energies from the JAX state, to 8 digits. The energies have heavy tails (index 1.7 from the largest 1% of deviations, 2.9 from the largest 0.1%).

Three more runs on 256 sites give -0.490382(12) from 968,160 samples, against -0.490393(21) from the verifier's second sampler. Averages over 20 samples of all ten runs are in `second/samples/long_runs_blocks20.npz`.

On pyrochlore 96 one chain from a random start read far too high for part of the run, which gives the large error.

What is left: neither 256 sites (one official run) nor 432 sites (none) has two official runs. The first sampler needs 20 hours or more on 2 cores and has no checkpoints in v1.14.3. The research verifier on the branch `research-index` has them.

## The verifier's burn-in

The verifier (v1.14.3) skips most of its burn-in on lattices: 16 sweeps run instead of 4,096 ([its issue 2](https://github.com/quantum-many-body-leaderboard/verifier/issues/2)). From random starts these states relax from above: at 64 sites the energy is -0.4914(21) in sweeps 16 to 32, and -0.49653(12) in sweeps 80 to 144. So the missing burn-in makes the result look worse here, not better. Our own runs burn in for 400 sweeps, and stored and random starts agree.

## What didn't work

- **The plain exponential**, `exp(-t E_L)`: near zeros it blows up, and on larger cells the chain runs away to configurations with very low E_L and small psi. At 192 sites it loses energy for every t of 0.3 or more.
- **Trimming outlying energies while refitting**: the training average fell, the sampled energy did not. Keep nearly all samples.
- **Saturating bond by bond** instead of through R: worse than a Lanczos step. E_L varies little only because its bond terms cancel, and a nonlinear function of each bond breaks that.

## Files

- `pair.cpp`, `pair.py`: projected pair states with O(1) ratios from one N x N matrix, their local energy, and sampling with the factor. `build.sh` builds the library.
- `refit.py`: fits f with the factor in place. `measure.py`: samples the result from stored and from random starts.
- `opt.py`: fits the pair function by stochastic reconfiguration. `dress.py`: writes the forecast, then samples.
- `entry/state.py`: the state in JAX for the verifier. `entry/state.cpp`: the same function for CPUs. They agree to 4e-13.
- `entry/fast.cpp`: the same function with memory, 10 to 15 times faster in the verifier's samplers. `entry/test_fast.py` checks it.
- `grow.py`: carries a fitted pair function to a larger cell. `kagome_start.py`, `kagome_forecast.py`: the 972-site test.
- `test_pair.py`: every ratio, local energy and factor against all configurations of a 16-site cell.
- `small_cells.py`, `small_fermions.py`: the exact tests.

Licence Apache-2.0.
