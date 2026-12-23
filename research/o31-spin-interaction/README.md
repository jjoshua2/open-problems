# O-31: why I barely moves with polarization

Research only. Library lookup first (INDEX): collective-oscillator-costs,
motion-amplitude-interaction-law, saturating-spin-response,
rpa-charge-jastrow-2d. FAILED F-076/F-077 are M/A spin pricing, not I.

## Derivation

Motion and amplitude in this family are charge-only: displacement and
P+Q amplitude depend on total density, not spin density. So in the
oscillator model only the charge mode enters, with
v(q,zeta)=sqrt(S0(q,zeta)^-2 + 8 rs/q^3), q=k rs,
S0 = sum_sigma f_sigma S0_sigma, qF_sigma=sqrt(2(1+sgn zeta)).

Per mode E=(Z-v)^2/(4Z), Z=1+ell_d(v-1-2aF). Large-v expansion:
E = v(1-ell_d)^2/(4 ell_d) + O(1). The O(v) term is independent of
amplitude fraction a, so in I=E10+E01-E11-E00 it cancels exactly.
Exact limit (sympy series + numeric v=5..80):
I_mode -> F (ell_1-ell_{1/2})(1+ell_1 ell_{1/2})/(4 ell_1 ell_{1/2}),
independent of v, hence of S0 and zeta. Corrections O(1/v).
Also Coulomb term dominates v: at rs22, q<=2, Coulomb fraction
>=0.936, so v(zeta=1)/v(0) <=1.025 there anyway (f-sum: plasmon
stiffness set by total density).

## Numeric test (spin_interaction.py, own implementation)

Continuum q integral, h(q)=h0 exp(-(q/2.5)^2) scanned (speeds not
refit; ratio is the prediction):
- rs22 h0=0.1: I=54.42,54.45,54.60,54.74 at zeta=0,.36,.8,1
  (ratios 1, 1.0006, 1.0034, 1.006) — magnitude matches archived
  51.7-55.6, predicted zeta drift only +0.3% at zeta=.8.
- rs10: ratio at zeta=1 is 1.015-1.017; rs30: 1.004. Drift grows
  at high density as Coulomb fraction falls.
- h0 scan 0.05-0.2 changes ratio <0.001 at rs22.

## Reading

Charge-oscillator physics predicts I(zeta) flat to <1% at rs>=22.
Archived spread 51.7-55.6 (~7%) is therefore NOT charge-mode
physics; it is leakage outside the model: spin-dependent base
nodes/backflow, exchange-hole dependence of h and F, finite shell.
That also explains M,A moving oppositely (redistribution (1,-1,0)):
spin leakage shifts M/A at first order but I only at second order
(mixed second difference of a charge-only perturbation).
Predictive use: I(zeta) from I(0) within ~1% at rs>=20 for this
family; do not use same argument for M or A (F-077).
Falsifier: a family with spin-dependent motion/amplitude should
show I drift >>1% at rs22.
