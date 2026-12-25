# Order in the conditioned-backflow stripe states

Item `X-hubbard-order-and-pairing`. Hubbard model on the square lattice, t = 1, no t', periodic cells. All numbers are our own sampling, research only. Forecasts and how they came out are in [FORECASTS.md](FORECASTS.md); most of them failed, and the notes below follow from that.

Spins lie in the plane, so the spin order is read from spin exchange, <Sx Sx + Sy Sy>, and M is the moment per site (at most 1/2). "Wall" is the line where the antiferromagnetic pattern changes sign.

## What the states contain (U = 8, 1/8 holes, charge period 8, spin period 16)

| row, from the wall | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| holes per site, 6x16 | 0.187(1) | 0.153(1) | 0.099(1) | 0.061(1) |
| holes per site, 6x32 | 0.191(1) | 0.150(2) | 0.100(2) | 0.059(1) |
| M, 6x16 | 0.049(2) | 0.151(1) | 0.248(2) | 0.305(2) |
| M, 6x32 | 0.045(1) | 0.151(2) | 0.249(3) | 0.306(3) |
| M, 16x32 (tables carried over) | 0.048(5) | 0.145(3) | 0.227(3) | 0.298(3) |

- **The order does not shrink with the cell.** At the largest distance on 6x32 the spin correlation is still the product of the two moments.
- **Against published profiles** (Zheng et al., Science 358, 1155, Fig. 4): peak M is 0.23 in AFQMC, 0.26 in DMRG, 0.29 in iPEPS, 0.36 in DMET. Ours, 0.305, is on the high side.
- **At half filling** the same kind of state gives M = 0.319(2) on 6x16 after a short training. The exact value for the infinite lattice is 0.280(5) (Qin, Shi, Zhang, arXiv:1605.09421), so these states probably overstate moments, though ours is a finite cell and not converged (-0.5176 per site).
- **Holes repel.** <h h> relative to independent holes with the same rows: 0.60 and 0.68 for neighbours (across, along), 0.93 on the diagonal, 0.95 to 1 beyond. No sign of bound pairs in the hole positions.
- **A hole weakens the spin bonds around it.** S.S on a bond of two spins: -0.294(1) with no hole among its six neighbours, -0.251(1) with one, -0.231(2) with two, then flat.
- **Pairing.** The d-wave bond correlation at least 5 rows apart is -0.0001(2) on 6x16, so an order parameter above about 0.02 is excluded for this state. This is weak evidence about the model: the state is one unpaired determinant and was never given a pairing term. [PAIRING.md](PAIRING.md) has the states with a pairing term. Published work without t' also finds no long-range pairing (Qin et al., PRX 10, 031016). The samples have heavy tails; `pairfar.py` prints how much they matter.

## How much of the order was put in

- **The period and the direction were put in**, through the symmetry that ties the orbital parameters. Nothing here tests them.
- **The size is set by the energy.** Scaling the spin part of the fitted one-body Hamiltonian while keeping the tables: moment x0.69 costs 0.0055 t per site, x0.84 costs 0.0034, x1.11 costs 0.0012, x1.23 costs 0.0111 (right panel). The tables were trained at x1, which favours x1.
- **Other starts on 6x16**, with the larger step size found by X-hubbard-wide-cells (0.02 x number of sites):

| start | spin wave: start, end | energy at the end |
|---|---|---|
| reference (`a16_ext`) | 0.299 | -0.7549 |
| strong stripe | 0.383, 0.323 | -0.75376(9) |
| middle stripe | 0.135, 0.246 | -0.75430(12) |
| antiferromagnet, no stripe | no stripe can form | -0.74770(8) |
| almost no order, small step, stopped early | 0.053 | -0.7452 |
| stripe of period 4, small step, stopped early | 0.168 | -0.7412(4) |

  A start above and a start below the reference both move towards it, in energy too, but they had not met when stopped. So the strength of the stripe is not simply inherited from the start; it lies between 0.25 and 0.32.

- **Imaginary time.** For any trial state d<O>/dtau = -2 cov(O_loc, E_loc). At first order the spin order falls by 1.0(3)% on the way to -0.7595. Going from the onsite state to the full state it really fell by 4.5% where the same formula said 0.5%, so this first-order estimate is far too small and does not bound the bias.

![Charge wave against squared spin wave; energy against moment](order.png)

### Are the long spin waves right?

Training can leave the softest spin waves wrong while the energy looks converged. In the 2D electron gas it did (thread "Plan new physics for new records"): `<S^2>` was 9.1 for 42 electrons, with false ferromagnetic correlations at long distance. `spin2.py` tests our states. It exchanges all pairs of opposite spins and gives `<S^2>` and the in-plane (Sxx + Syy) and out-of-plane (Szz) structure factors at every momentum; on 4x4 it matches the exact `<S^2>` to 14 digits. In an ordered antiferromagnet all of them must vanish at long waves (Goldstone's theorem), also when the moments point in a fixed plane.

| state | electrons | `<S^2>` | per site | in-plane at the longest wave | largest, at |
|---|---|---|---|---|---|
| 6x16, 1/8 holes, U = 8 | 84 | 3.0(6) | 0.031 | 0.067(5) | 2.8, stripe wave |
| the same from a strong start | 84 | 4.2(10) | 0.044 | 0.055(5) | 3.6, stripe wave |
| the same from a middle start | 84 | 0.7(3) | 0.007 | 0.054(6) | 1.5, stripe wave |
| 6x16 without stripes | 84 | 1.8(3) | 0.019 | 0.055(5) | 2.6, (pi, pi) |
| 6x16 without stripes, paired | 84 | 0.3(2) | 0.003 | 0.047(5) | 1.9, (pi, pi) |
| 6x24, 1/12 holes, U = 8 | 132 | 2.8(13) | 0.020 | 0.046(6) | 3.6, stripe wave |
| 12x12, 1/6 holes, U = 10 | 120 | 4.2(7) | 0.029 | 0.101(10) | 2.8, stripe wave |
| 12x12, 1/6 holes, U = 15 | 120 | 5.1(7) | 0.035 | 0.086(6) | 3.2, stripe wave |

- **No false ferromagnetism.** The long waves are weak in every state and the largest peak is always the antiferromagnetic or stripe one.
- **The size of the moment is the soft direction here.** The peak still differs by a factor of 2.4 between the starts on 6x16, while their energies differ by less than 0.002. So the moment is uncertain by about the spread between starts (0.25 to 0.32), and the period was put in, as said above.
- `<S^2>` is not exactly 0, so the states are not pure singlets. A state with fixed moments on a finite cell can't be one.

## What the learned tables mean

`f0`, `fm` and `ja` hold 1,016 independent numbers. `project.py` finds the closest state (quantum metric) in which they follow a short formula:

| version | numbers | energy on 6x16 |
|---|---|---|
| full tables | 1,016 | -0.75489(6) |
| `exit` | 14 | -0.75395(38) |
| `exit1` | 11 | -0.75311(38) |

**The main term is a count of exits.** An electron passing a site that already holds the opposite spin is suppressed, by less the more of the four neighbours it could leave to: `log D = const + g n_open`, with g = 0.10, 0.14 to 0.16, 0.22, 0.23 and 0.22 at U = 6, 8, 12, 16 and 20. It grows with U up to about 12 and then levels off; both of our forecasts for it above U = 12 were wrong. The spin-mixing gate `fm` can be replaced by neighbour counts with no measurable loss.

## Rules that were tested

1. **Every hole on a line flips the antiferromagnet** (hidden order, exact in one dimension at large U). **Rejected.** The correlation with hole-parity signs decays to zero within about 7 sites, while the plain one stays near 0.1. At fixed distance beyond 6 sites the sign does not depend on how many holes lie between. The sign pattern is tied to the lattice and not to the holes. Our states have fixed walls by construction, so this rejects the rule for them and not for a fluctuating stripe.
2. **Diluted molecular field**, 2 M_i / s_i = tanh(2.61 n_i <M>_nn / s_mean). Fits U = 8 and 12 at 1/8 holes to 2% and half filling to 5%, misses 1/6 holes by 10.6%, 1/12 holes by 27% and period 4 by 47%. At 1/8 holes it also passed its forecast at U = 16 and 20 (5% and 6%) without refitting. **Rejected as a law** across fillings and periods. Read locally it looks better, but plain smoothness does as well (`localnull.py`).
3. **Charge wave = 0.79 x (spin wave)^2**, first harmonics. Four published methods whose charge waves differ by a factor 4.6 give 0.66 to 0.92 (exponent 2.25), our two trained states 0.76 and 0.78. The square is the known Landau form (Zachar, Kivelson, Emery, PRB 57, 1422); the common coefficient across methods is what we haven't seen stated. **It missed its own forecast**: the half-trained middle start gave 1.12 against 0.64 to 0.96 (0.70 once trained further, 0.83 from the strong start). The number falls with U: 0.86, 0.78, 0.66, 0.62, 0.58 at U = 6, 8, 12, 16, 20, and other fillings and periods 0.99 to 1.59. Use it to compare converged states at this one point.

Consistent with rule 3, weakening only the spin part (moment x0.69) takes the charge wave to 38%, while removing the charge field leaves 90% of the moment. Spin leads, as Xu et al. (PRR 4, 013239) also concluded.

## States worth picking up

- `states/f6_6x12_nel60.npz`: 1/6 holes, stripe period 6, **-0.8273(3)** on 6x12 after 100 steps. The listed 6x48 value at that filling is -0.82075.
- `states/f12_6x24_nel132.npz`: 1/12 holes, period 12, **-0.6730(2)** on 6x24 after 80 steps and still falling. The best open 6x48 entry is -0.6730.

Both cells are held by `X-hubbard-6x48-other-fillings`.

## Files

`obs.cpp`, `obs.py` (exchange, bonds, one-body and pair transfers; build with `bash build.sh obs`), `test_obs.py` (all pass against exact operators on 4x4), `order.py` and `oana.py` (profiles), `pairing.py`, `pairfar.py`, `holes.py`, `respond.py`, `stiffness.py`, `starts.py`, `project.py`, `compact.py`, `molecular.py`, `localnull.py`, `published.py`, `landau.py`, `figure.py`. Measured data are in `order_data/`; the 16x32 file keeps only the block average of the correlations, so its errors can't be recomputed.
