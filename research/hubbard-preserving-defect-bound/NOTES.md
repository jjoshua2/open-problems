# Charge-preserving kinetic energy on half-filled Hubbard chains

Item: X-hubbard-preserving-defect-bound.
Claim commit: 6fc498ae246371d758436d0e94a0f353bdae3d7c.
Pre-claim index_commit: f9c62da12acb64c50d8305c33694ba9ba75d92b9.

## Setup

Half-filled Hubbard chain, even L >= 4, open or periodic, t = 1, H = K + U D.
K includes its hopping sign. D counts double occupancies. K_pres is the part of K whose hops leave D unchanged. The prior bound in research/five-physics-tests/hubbard/README.md is the operator estimate ||P_m K_pres P_m|| <= 4m, hence |<K_pres>| <= 4 <D> on every state.

Let deg_pres(x) be the number of directed preserving hops out of configuration x. It equals the number of bonds of x with exactly one defect, where a defect is an empty or doubly occupied site. Let N_dd(x) be the number of bonds whose two endpoints are both defects.

## Proved statements

1. Sign gauge. Define an onsite sign: on even sites, +1 if the site is doubly occupied and -1 otherwise; on odd sites, -1 if the site is empty and +1 otherwise. Let S be the product of these signs. Checking the eight local hop types on a bond between opposite parities shows that every preserving hop reverses S and every changing hop preserves S. Thus S K_pres S = -K_pres and S K_change S = K_change. The periodic seam of an even ring joins opposite parities, so the same rule applies. For a ground state, the variational comparison with S psi gives <K_pres> <= 0.

2. Degree bound. For any real state, |<K_pres>| <= <deg_pres>. Each preserving matrix element has absolute value 1, and 2|a b| <= a^2 + b^2.

3. Counting identities, checked configuration by configuration:
   periodic: deg_pres = 4 D - 2 N_dd
   open: deg_pres = 4 D - (delta_0 + delta_{L-1}) - 2 N_dd <= 4 D - 2 N_dd.
   Therefore <N_dd> >= <D>/2 implies <deg_pres> <= 3 <D>, and hence |<K_pres>| <= 3 <D>.

The constant 3 is conditional. The hypothesis <N_dd> >= <D>/2 is not proved. It is false for some excited states and for configurations with isolated defects, so it is not an operator inequality.

## Diagnostic exact diagonalization

These are sparse binary64 ground states, not certificates.

| chain | U | |<K_pres>|/<D> | <N_dd>/<D> |
|---|---:|---:|---:|
| P6 | 2.5 | 1.738736 | 1.010469 |
| P10 | 2.0 | 1.733583 | 1.010069 |
| P12 | 2.0 | 1.48610 | |
| O8 | 2.0 | 1.284114 | 1.000260 |
| O10 | 2.0 | 1.367442 | 1.001699 |

Scanned minima of <N_dd>/<D> stayed above 0.97: P6 0.9736 at U=5, P10 0.9755 at U=4, P8 0.9949 at U=8, P12 0.9889 at U=5. The largest ground-state bond channel/delta was 0.5132 on P6 and 0.6501 on O4, both below 3/4. The largest ground-state bond |k_pres|/delta was about 0.435, below 1/2.

Excited states of P6 reach |<K_pres>|/<D> = 2.3028 at U=1 and 2.5525 at U=2.5, so no operator inequality can give the constant 2.

The channel probability can exceed half the bond defect expectation, so |k| <= channel <= delta/2 does not prove constant 2.

## Consequence if the missing hypothesis holds

If <N_dd> >= <D>/2 on the ground state, the prior argument with constant 4 replaced by 3 gives liminf f_change >= 1 - 3 pi/16 > 0.41095 for every fixed U > 0. At U=4 the dimer comparison gives 1 - (3/4)(1 - pi(sqrt(2)-1)/4) > 0.49399. These numbers are conditional, not proved.

## Gap

No proof and no counterexample for |<K_pres>| <= 2 <D>. The next step is a ground-state lower bound <N_dd> >= <D>/2, or a direct bound on the preserving coherence that uses <K_pres> <= 0.
