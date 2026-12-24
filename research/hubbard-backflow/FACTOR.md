# The local-energy factor on striped Hubbard states

Item `X-hubbard-pairing-tprime-12x12`, 2026-12-24. Hubbard model, 12x12 periodic, 60+60 electrons (1/6 holes), no t', energies per site in units of t.

**State.** `Psi = psi exp(-t a u) (1 - t (1 - a) u)`, `u = E_L - m`, `a = 1 / (1 + (R / q)^2)`, `R` = sum over moves of `|H psi(x') / psi(x)|^2`. `psi` is the unpaired striped state (period 6), `E_L` its own local energy, `m` its mean energy. The form comes from `X-lattice-energy-factor` (spin models). Nothing is trained: `t`, `q` and `m` are read off 512 samples of `psi`.

## Results

| U | parent, last training averages | with the factor, direct samples | forecast before sampling | listed value |
|---|---|---|---|---|
| 10 | -0.7620 | **-0.76525(27)** | -0.7646(6) | -0.76179 |
| 15 | -0.6662 | **-0.66886(22)** | -0.6691(8) | -0.66690 |

Settings: t = 0.06, q = 469, m = -0.7620 at U = 10; t = 0.05, q = 399, m = -0.6663 at U = 15. 6,144 direct samples at U = 10 and 2,304 at U = 15. 

Official verifier (v1.14.3, `score`, seed 1): **U = 10: -0.764632(72)** from 16,384 samples, qualified, with warnings for tails and modes. That is on the forecast and 2.2 combined standard errors above our own sampling. **U = 15: -0.66863(12)** from 8,192 samples, qualified, with warnings for R-hat (1.022), sample size and tails; 0.0017 below the listed value and on the forecast.

1. **The factor works on doped electrons, not only on spins,** and the gain can be forecast from samples of the parent. The gain on 6x16 at U = 8 and 1/8 holes, reweighted from 256 samples, is 0.0026(9).
2. **It leaves the order alone.** At U = 10, parent against multiplied state (4,096 and 5,632 samples):

| | parent | with the factor |
|---|---|---|
| charge wave, amplitude per site (period 6) | 0.0426 | 0.0414 |
| charge peak in the density correlations | 0.1947(33) | 0.1922(28) |
| spin peak next to (pi, pi), along the stripe period | 3.40(5) | 3.27(5) |
| the same across it | 3.23(6) | 3.31(5) |
| spin peak at (pi, pi) | 1.62(4) | 1.66(4) |
| doubly occupied sites | 0.0277(2) | 0.0278(2) |

   So 0.0033 of energy comes from short-range corrections, and the stripe is not an artefact of a state that is still too high. The moments lie in the spin plane, so the z peaks here show only part of the spin order.
3. **Pairing is not needed to pass the listed state.** On this cell at U = 10 the paired state without stripes had reached -0.7599 after about 50 steps, 0.002 above the stripe's -0.7620, and its training was stopped there. The paired stripe was not trained on this cell.

## Limits

- The multiplied state does not vanish where `psi` does, so its local energy has a longer tail. See the outcome of F8 for the one extreme sample.
- One local energy of `Psi` needs the parent's local energy on all moves, about 280 here, so measuring costs about 280 times more than for the parent.

## Code

`factor.py` (reweighting and direct sampling), `test_factor.py` (local energy against a direct sum over moves, sampler against the exact distribution on a small cell). `entry/factor/`: host state for the official verifier and its files, made by `make.py`.
