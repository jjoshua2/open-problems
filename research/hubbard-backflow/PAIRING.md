# A pairing term in the conditioned-backflow states

Item `X-hubbard-pairing-term`, 2026-12-24. Hubbard model, U = 8, no t', periodic cells, energies per site in units of t. Own sampling, research only, no verifier run.

**State.** The determinant becomes a Pfaffian: `psi(x) = J(x) Pf[ R F R^T ]` with the same conditioned hopping `R = P_x B(x) E(x)` as before and an antisymmetric pair function `F` over both spins. If `F` is built from the old orbitals only, this is the old state exactly. All tables, the orbitals and 39 kinds of singlet bond (|dx|, |dy| <= 2, on every row of the stripe) are trained together.

## Results

| cell | state | unpaired | paired | gain |
|---|---|---|---|---|
| 6x16, 1/8 holes | stripe | -0.75516(5) | -0.75544(6) | 0.0003(1), 3.5 standard errors |
| 6x12, 1/6 holes | stripe, period 6 | -0.82880(6) | -0.82930(11) | 0.0005(1), 4 standard errors |
| 6x16, 1/8 holes | no stripe | -0.74770(8) | -0.75105(15) | 0.0034(2) |

The striped 6x16 and 6x12 rows pool two samples each; the first sample alone gave larger gains for 6x16 (0.0005). Training was of equal length within a few steps (76 paired against 70; 30 and 30; without stripes 60 paired steps on top of the unpaired state's 80, which had stopped falling).

1. **Pairing helps, and it is d-wave.** The same training started from s-wave pairs gives -0.75488(13) after 36 steps, no gain, where the d-wave start had -0.75551(13). A strong field hurts: 0.1 t on the untrained tables costs 0.005.
2. **Stripes push pairing out.** Mean d-wave bond correlation at least 5 rows apart (`pairlong.py`), and spin order:

| 6x16 state | d-wave | equal signs | spin order M |
|---|---|---|---|
| stripe, unpaired | 0.0001(1) | 0.0000(1) | 0.181(2) |
| stripe, paired | 0.0002(2) | -0.0001(2) | 0.180(2) |
| no stripe, unpaired | 0.0001(1) | 0.0001(2) | 0.139(2) |
| no stripe, paired | **0.0021(2)** | 0.0002(2) | **0.105(4)** |

   Without stripes the pairs keep d-wave order over the whole cell (amplitude about 0.046) and weaken the antiferromagnet. In the stripe neither happens.
3. **The stripe still wins, by less.** The gap between the two states shrinks from 0.0075 to 0.0044.
4. **The trained pairs follow a short formula.** `pairmf.py` fits `F` by a one-body Hamiltonian plus a short-ranged pairing field with -log overlap^2 = 0.025. On neighbouring sites the field is about -0.05 t along the stripe period (y) and +0.02 t across (x), with the same sign in every stripe. A field like this moves the state to longer cells without training:

| cell | paired, carried from 6x16 | unpaired |
|---|---|---|
| 6x32 | -0.75495(12) | -0.75369(10) carried the same way; -0.75445(5) trained there; -0.7548 carried from another 6x16 state (N-04 log) |
| 6x48 | -0.75455(17) | -0.75435(9), entry #179 |

   The unpaired Hamiltonian has almost no gap at the Fermi level (0.001 t), so its orbitals change from cell to cell; the paired one has 0.11 t. That is our reading of why it carries over better, not a tested statement.

## What is known and what is new

- **Known:** stripes suppress pair correlations at 1/8 holes ([Marino, Becca, Tocchio](https://arxiv.org/abs/2111.04623)), and stripes and uniform d-wave states lie within about 0.01 t ([Darmawan et al.](https://arxiv.org/abs/1808.06327)). [Qin et al.](https://arxiv.org/abs/1910.08931) find no superconductivity in the model without t'. Our results agree.
- **We have not seen before:** the size of these effects in a state as low as this one, and a trained pair function reduced to a short field and carried to longer cells.

## Follow-up: a diagonal hop and 1/6 holes

Item `X-hubbard-pairing-tprime-12x12`, same day, own sampling.

| cell | state | paired | unpaired | long-distance d-wave, paired |
|---|---|---|---|---|
| 6x16, 1/8 holes, U = 12, t' = +0.25 | stripe | -0.66699(14) | -0.66674(7) | 0.0006(2) |
| 6x16, 1/8 holes, U = 12, t' = -0.25 | stripe | -0.61480(18), fewer steps | -0.61512(11) | -0.0001(2) |

- **No clear gain from pairs in the stripe with either sign of t'.** At t' = +0.25 there is a hint of d-wave order at three standard errors. The t' = -0.25 row is not a fair comparison: the paired state had fewer than 20 steps against 50.
- **At 1/6 holes the unstriped paired state comes closer to the stripe.** 6x12, U = 8: training averages of about -0.8276 without stripes after 85 steps, against -0.82930(11) for the paired stripe, a gap of 0.002 (0.0044 at 1/8 holes). 12x12, U = 10: about -0.7599 after about 50 steps against -0.7620 for the unpaired stripe. Both unstriped trainings were stopped, not converged, so these gaps are upper limits.
- On 12x12 the listed value was passed without pairs, with the local-energy factor: [FACTOR.md](FACTOR.md).

## Limits

- One width (6) and 8 rows of distance at most, so "order" means within the cell.
- 84 electrons without stripes is an open shell on 6x16, which can favour the paired state. Part of the 0.0034 may be that.
- Records: the two-body response of N-04 gains about ten times more (-0.75935 on 6x16) than pairing does in the stripe. Pairing alone sets no record there. Whether the two gains add is untested.

## Code

`ppf.cpp`, `ppf.py` (build with `bash build.sh ppf`), `pairtrain.py`, `pairmf.py`, `paircheck.py`, `pairlong.py`, `spinlong.py`, `pairscan.py`, `pairslope.py`, `pairfit.py`, `pairrun.py`. `test_ppf.py` checks amplitudes, local energies, updates and all derivatives on every 4x4 configuration, `test_pairlong.py` the pair correlation against the written-out operators; both pass. States: `states/p16_paired.npz`, `states/p12_f6_paired.npz`, `states/p16_nostripe_paired.npz`. One step on 6x16 takes about 18 s on 4 cores, 4 times the unpaired state.
