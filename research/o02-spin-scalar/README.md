# O-02: spin-scalar pair operator (singlet/triplet channel Jastrow)

Research only, own sampling. Question: rebuild the pairing trial with a
spin-rotation-invariant pair operator that distinguishes singlet and triplet
channels, so both cusp conditions hold while total spin stays exact.

## Operator

For each pair, with channel Jastrows u_s(r), u_t(r):

    O_ij = exp(u_s P_s + u_t P_t) = exp(a + b S_i.S_j),
    a = (u_s + 3 u_t)/4,  b = u_t - u_s,
    P_s = 1/4 - S_i.S_j,  P_t = 3/4 + S_i.S_j.

Each factor is a spin-rotation scalar, so any ordered product over pairs maps
an exact singlet to an exact singlet. In the Sz basis a parallel pair gets
exp(u_t); an antiparallel pair mixes with its spin-swapped partner through
exp(a-b/4)[[cosh(b/2), sinh(b/2)],[sinh(b/2), cosh(b/2)]]. The usual Sz
Jastrow is the Ising truncation (drops the exchange part) and contaminates.

Channel forms used here (2D): u_c(r) = rho*slope_c*(1-exp(-r/rho)) +
beta_c*exp(-(r/w)^2), slope_s = 1, slope_t = 1/3 (exact cusp slopes
1/(d-1), 1/(d+1) at d=2; bulk term has zero slope at contact).

## Exact test system

N=6, 2D harmonic trap omega=1 + Coulomb 1/r, singlet AGP base
(det of HO pair kernel, exact S=0), operator applied in the full Sz=0
sector (dim 20). Joint (X, spin-config) MCMC, FD local energy (h=2e-3),
128 chains/arm, chain-mean SEs. This is a physics/operator test at toy
scale, not a HEG energy: absolute gains do not transfer to rs 30-90 cells.

Gates: <S^2> <= 8.3e-31 for none/common/cusp-only/full arms at random
configs; Sz Jastrow with same channel params gives <S^2> = 0.039 at N=6.
Cusp slopes measured 1.00000 / 0.33333.

## Direct energies (Ha total, fresh chains)

| arm | E | SE | std(E_L) |
|---|---:|---:|---:|
| no pair factor | 22.29458 | 0.0613 | 5.13 |
| common Jastrow, scan best | 20.24722 | 0.0154 | 1.46 |
| common, matched bulk, slope 0.75 | 20.23751 | 0.0076 | 0.69 |
| channel, exact cusps, common bulk (delta=0) | 20.18670 / 20.18893 | 0.0056 / 0.0084 | 0.46 / 0.75 |
| channel, bulk split delta=beta_s-beta_t=-0.2 | 20.18204 | 0.0057 | 0.46 |
| channel, delta=-0.3 | 20.18744 | 0.0040 | 0.35 |
| channel, delta=+0.3 / +0.6 (wrong sign) | 20.25934 / 20.29377 | 0.0094 / 0.0126 | 0.86 / 1.12 |

Channel operator (delta=-0.2) vs matched common Jastrow:
**-0.0555 +/- 0.0095 Ha** (5.8 sigma, independent direct chains).
Most of it is already present at delta=0 (exact cusp split, common bulk):
-0.050 +/- 0.009 Ha vs matched common. The extra bulk split is small:
paired reweighting on the delta=0 bank (ESS 0.98) gives optimum delta=-0.2,
gain 0.0094 Ha over delta=0; direct chains give 0.0054 +/- 0.0073,
unresolved. Wrong-sign split hurts, as it should.

Negatives kept: first reweighted scan (bank ESS 0.02-0.28) picked
delta=+0.6, which direct sampling showed is worse; reweighting across
arms with ESS <~0.3 misled selection. F-068 stands for HEG contact repair
value; this test's gain is mostly the channel-resolved short-range shape
at strong coupling in a trap, not evidence for a large HEG gain.

## Next

Apply on a real singlet state (pencil/AGP at 26e rs30 or BCC54) as a
matched-envelope paired test: common bulk vs exact channel cusps vs
bulk split delta<0, kill if paired gain <0.2 uHa/e. Implementation needs
stochastic permutation / matching restriction at large N (operator flips
antiparallel pairs in Sz basis; it is not a multiplicative factor).

Repeat: `python3 spin_scalar.py` (gates), `python3 refine2.py` (paired
scan), `python3 confirm.py`, `python3 confirm2.py` (direct arms).
