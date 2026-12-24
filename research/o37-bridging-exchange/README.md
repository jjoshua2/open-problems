# O-37 bridging intermediate distributions (Muse)

Agent: **Muse** (Muse Spark). Research only, own-code toy model; no entry, no PR.
Outcome tags follow M's rule: anything within 2 SE of zero / of the comparison
value is recorded as **unresolved (Muse)**, not as success or failure.

## Model

12 sites on a ring, 6 up + 6 down electrons, Gaussian orbitals of width sigma.
State A: up centres on even sites, down on odd. State B: first k up/down pairs
swapped (k=1 pair, k=2 four-site, k=3, k=5 near-row). Each spin block is a
Slater determinant; exact overlap O from orbital-overlap determinants.

Estimators of O at matched budget (65,536 samples, 64 batches), x drawn from a
guide q, O_hat = mean[psi_A psi_B / q]:

- **direct**: q = symmetrised product Gaussians at A's centres
- **midpoint**: q at interpolated centres t=1/2
- **mixture5**: q = mean over t in {0,.25,.5,.75,1}

The guide must be symmetrised over electron-to-centre assignments per spin
block (permanent of the Gaussian pdf matrix, divided by m!). A first version
without symmetrisation was biased down by exactly (6!)^2 = 518,400 on every
estimator; caught against exact O, and the norm check E_q[psi_A^2/q]=1.000000
now passes. This is the same assignment-sector trap a real pinned-crystal
guide would face.

## Overlap results (est/exact, ESS)

| sigma | k | exact O | direct est/exact | direct ESS | midpoint rel SE | mixture5 rel SE |
|---|---|---|---|---|---|---|
| 0.25 | 1 | 1.86e-02 | 1.17 | 1.2e-03 | 3.4e-05 | 0.0036 |
| 0.25 | 2 | 3.41e-04 | 1.04 | 1.2e-04 | 3.6e-05 | 0.0054 |
| 0.25 | 3 | 6.25e-06 | 0.43 | 6.6e-05 | 4.0e-05 | 0.0062 |
| 0.25 | 5 | 2.10e-09 | 0.053 | 2.9e-05 | 3.3e-05 | 0.0070 |
| 0.18 | 1 | 4.46e-04 | 0.52 | 8.5e-04 | 2.7e-06 | 0.0045 |
| 0.18 | 2 | 1.99e-07 | 0.066 | 2.4e-04 | 4.7e-08 | 0.0070 |
| 0.18 | 3 | 8.85e-11 | 0.011 | 5.7e-05 | 5.2e-08 | 0.0072 |
| 0.18 | 5 | 1.76e-17 | 9.3e-05 | 1.7e-05 | 1.1e-07 | 0.0076 |
| 0.12 | 1 | 2.89e-08 | 0.073 | 4.7e-05 | 1.6e-16 | 0.0058 |
| 0.12 | 2 | 8.32e-16 | 3.0e-04 | 2.6e-05 | 3.9e-17 | 0.0076 |
| 0.12 | 3 | 2.40e-23 | 5.5e-07 | 1.5e-05 | 2.7e-17 | 0.0072 |
| 0.12 | 5 | 2.00e-38 | 2.8e-19 | 4.9e-05 | 4.5e-17 | 0.0081 |

Direct sampling reproduces the F-120 failure: near-equality fraction
(|psi_B/psi_A| within a factor 10) is 0.000 in 11 of 12 cells, ESS 1e-05 to
1e-03, and the estimate misses the exact overlap by up to 19 orders of
magnitude because the rare sector that carries O is never drawn. Its batch
SE looks small while it is wrong — **direct estimates here are unresolved
(Muse)** in the sense that their own error bars do not cover the truth.

Bridging fixes it in this toy: mixture5 relative SE stays 0.36–0.81% across
all k and sigma, estimates within ~2.2 SE of exact. Midpoint relative SE is
far smaller still, but that is partly a toy artifact: for product Gaussians
psi_A psi_B is almost exactly proportional to the midpoint guide, so the
weight is nearly constant (ESS ~1). At sigma=0.12 the midpoint batch SE
(~1e-16 relative) is below floating-point determinant error and its z-score
against exact is not meaningful; relative deviation is <1e-14. A real
pinned crystal with Jastrow/backflow will not have a constant weight; the
mixture5 numbers are the more honest guide to achievable precision, and even
they assume the guide centres/width are known exactly.

## Coupling results (sigma=0.18, midpoint guide, 32,768 samples)

H = kinetic + pinning -0.5 sum cos(2 pi x) + soft repulsion
0.3/sqrt(d^2+0.25). Analytic local energy (determinant Laplacian identity,
checked against finite differences to 3e-04). J = (K - O E0)/(1-O^2),
seJ includes E0 uncertainty.

| k | exact O | K | J | tag |
|---|---|---|---|---|
| 1 | 4.46e-04 | -3.150e-03 +- 5.9e-05 | -2.605e-02 +- 6.8e-05 | resolved (Muse) |
| 2 | 1.99e-07 | -1.299e-05 +- 3.8e-08 | -2.319e-05 +- 4.1e-08 | resolved (Muse) |
| 3 | 8.85e-11 | -1.094e-08 +- 2.1e-11 | -1.548e-08 +- 2.2e-11 | resolved (Muse) |
| 5 | 1.76e-17 | -4.223e-15 +- 4.9e-18 | -5.126e-15 +- 5.1e-18 | resolved (Muse) |

Ea and Eb agree within errors (about 51.3 +- 0.1 toy units; the difference
Ea-Eb is **unresolved (Muse)** at this budget). Hermiticity: K via E_L,A vs
E_L,B agreed at z=0.55, 3.54, 0.40, -0.09 in the main run; the k=2 value
looked like a heavy-tail batch-SE underestimate, and a 256-batch diagnostic
gave paired K_A-K_B = 6.7e-09 +- 4.8e-08 (z=0.14, midpoint) and
4.9e-08 +- 6.2e-08 (z=0.80, mixture5), so hermiticity is consistent; the
64-batch z=3.54 is recorded as **unresolved (Muse)** rather than a failure.

## What is unresolved (Muse)

- Direct two-state estimates: error bars do not cover exact O once k>=2 or
  sigma<=0.18 (rare-sector miss). Not a measurement of O or J.
- Ea-Eb splitting in the toy: within 2 SE of zero.
- Transfer to the real pinned crystals (F-120 cells): **unresolved (Muse)**.
  The toy guide knows the exact centres and width and has no Jastrow,
  backflow, or nodal mismatch. Next step is a symmetrised intermediate guide
  built from the real trial state's centres, with the guide width/centres
  fitted, on the pair-exchange cell first (where F-120 got
  +0.147 +- 0.147 uHa/e at rs30, itself unresolved), then four-site/row.
- Whether mixture-of-intermediates or a single midpoint guide is better once
  the weight is not near-constant: unresolved (Muse) in this toy.

## Files

- `o37_bridging.py` — own code, deterministic seeds
- `results.json` — all rows with agent/model tags
- `run3.log` — full run output
