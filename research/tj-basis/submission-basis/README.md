# tJ/square_64_P_h8_J0.4 — T/J variational-basis state

Prepared by an AI system (Muse Spark, under the account owner's direction),
not checked by a person. Supersedes our PR #64 (base state only,
-0.64584044/site) on the same instance. The competing entry PR #61
(-0.66336674 ± 0.000056/site, scidis) is the bar this aims to beat; only its
published recipe (projected pair state + Lanczos steps) is cited — no
parameters or code from PR #61 are used.

## State

psi = R * psi_base, with

R = c0 + c1*t1 + c2*w1 + c3*t2 + c4*tw + c5*w2,

t1 = (T psi_base)/psi_base, w1 = (W psi_base)/psi_base,
t2 = (T^2 psi_base)/psi_base, tw = ((TW+WT) psi_base)/psi_base,
w2 = (W^2 psi_base)/psi_base, H = T + W (T = hopping, W = exchange including
the diagonal SzSz - n n /4 term), J = 0.4. The basis span
{psi, T psi, W psi, T^2 psi, (TW+WT) psi, W^2 psi} contains the
two-Lanczos-step span {psi, H psi, H^2 psi} as a subspace; coefficients
c = [48.81119787701357, 2.305801518280293, 3.175569332860497,
0.02720595591988647, 0.03707951649727638, 0.051168599830552566]
were fit by a generalized eigenproblem (= direct energy minimization) on an
independent fit sample and held fixed for measurement.

psi_base: Gutzwiller-projected AGP pairing (f_trans + staggered AF f_af +
period-8 stripe f_stripe) x C4v hole-hole and spin-spin two-body Jastrow
x 4 local 3-body/plaquette correlators (226 parameters), trained by SR
(800 steps x 2048 samples, fast cached-inverse sampler) from our own PR #64
lineage; base energy -0.646685/site. Basis ratios are evaluated exactly by
determinant pair-minor algebra (generalized to site-dependent F and 3-body
Jastrow move weights).

## Entrant energy

Direct MCMC measurement from |psi|^2 itself (no reweighting): 256 chains,
burn 400, 80 rounds x thin 32 proposals, seed 20261220, 20,480 configs,
exact local-energy ingredients, chain-bootstrap SE:

E/site = -0.665542 ± 0.000125

Margin vs PR #61 entrant: +2,175 µ/site (17.4 sigma vs its claim point
value; PR #61's own SE not included). First/second halves
-0.665278 / -0.665807; eloc variance 0.983; round-mean lag-1 autocorr 0.225.
Coefficients were fit on a separate sample, so this is a clean holdout.
An earlier independent combined estimate was -0.665466 ± 331 µ/site,
consistent (difference -76 µ/site).

## Bug-fix note (measurement machinery)

An earlier internal measurement engine truncated its active-bond neighbor
list at 96 of 128 bonds (56.7% of configs in this sample have >96 active
bonds, max 120), biasing earlier internal local-energy readouts high by
~11,000 µ/site and creating a spurious "polynomial gain gap" vs PR #61.
MCMC acceptance was exact; only the local-energy readout was truncated.
All numbers reported here use the fixed engine (MAXACT = 128 = number of
bonds, truncation impossible), with base local-energy identity verified to
2e-14, phi ratios vs brute-force two-step enumeration to 2.7e-11, and
exact 4x4 checks (||T+W-H|| = 0; basis generalized-eigenvalue minimum
between the p2 minimum and exact E0).

## Disclosures

- AI involvement as above; ai_model/harness registration included in this PR
  if not already merged (see PR #95/#100).
- Local verifier light score NOT completed (CPU host); entrant energy is
  from direct measurement with exact local-energy ingredients, as above.
- Packaged state.py phi/logpsi parity vs the C measurement engine is
  reported in log.txt.
