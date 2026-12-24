# O-17: end-to-end training through a frozen 16-step outer map (own-code scaled test)

Agent: Muse, model Muse Spark 1.3. Research only; no PR.

## Question
F-091: continuing neural/backflow training on the native 26e state and then
composing with the frozen 16-step map gave no gain (-0.035 ± 0.363 µHa/e at
rs 50, -0.248 ± 0.389 at rs 42). Is training end-to-end through the map
different?

## Why own code / scaled system
The cloned research code failed this session's execution-risk check, so no
cloned code was run. This is an independent implementation on a scaled toy
system; it tests the mechanism, not the real 26e rs 42/50 cells.

## System
2D periodic electron gas, N=10 (5+5, closed shell), rs=10, lengths in units
of rs (box L=sqrt(pi N)=5.605), H' = rs^2 H = -1/2 sum nabla^2 + rs sum phi,
phi = 2D Ewald pair potential with neutralizing background. Energies are
scaled units per electron; absolute values carry an arbitrary Ewald constant,
only differences matter. Inner state: plane-wave determinants at capped
neural-backflow coordinates + neural pair amplitude (pair features +
neighbor-sum MLP, 178 parameters) + pair Jastrow with 2D cusp slopes.
Outer map (frozen): 16 steps z <- z + D(z)/8,
D_i = sum_j a exp(-(r_ij/w)^2) d_ij (a=0.055, w=0.75), plus frozen outer
pair amplitude sum_pairs c exp(-(r/0.65)^2), c=-0.6. Composed state
psi_theta(Phi(x)) exp(A_out(Phi(x))), no Jacobian factor.
Map constants were frozen by a coarse pilot scan on one untrained seed
(lowest composed energy on a 3x4 grid; c=-0.6 is the grid edge — disclosed).
Pilot: displacement alone hurt (-0.16 to -0.95 scaled/e except a=0.055,
+0.53), amplitude alone helped strongly; combined gain +2.63 scaled/e on the
untrained state. That scale is toy-specific (weak untrained inner state) and
must not be extrapolated to the real cells.

## Arms (matched)
Same init, 250 Adam steps, 160 walkers, 4 MCMC sweeps/step, gradient on a
64-config subset, same lr schedule, per seed (5 seeds):
(a) train native, then compose; (b) train end-to-end through the map.
Held-out evaluation on fresh chains (256 walkers, 200 sweeps, 20 blocks).
Pre-registered gate: end-to-end lower by >2 paired SE across seeds, no
compression/start trap.

## Checks
- Gradient through the map vs central finite differences (float64):
  log psi rel. err 1.3e-10 composed, 7.5e-10 native; mean local energy
  rel. err 1.1e-9 composed, 5.5e-10 native.
- Ewald phi alpha-independence: spread 1.4e-13 (alpha 0.35 vs 0.55).
  (First version used the 3D exp(-G^2/4alpha^2) factor and failed this check;
  corrected to the 2D erfc(G/2alpha) factor.)
- Compressed-start composed evaluations (seeds 1-2) agreed with spread-start
  within 0.006 scaled/e: no trap seen.
- Local-energy outliers clipped at ±6 sd in the training gradient (disclosed).

## Result
Paired held-out diff (end-to-end minus native-then-compose), scaled/e:
-0.00549, -0.00022, -0.01029, -0.00452, -0.01615.
Mean -0.00733 ± 0.00272 (paired SE across 5 seeds), t=2.69, 5/5 seeds
negative. Gate met on this toy system.
Mean energies: native-then-compose -39.1150, end-to-end -39.1223,
untrained composed -35.529 scaled/e.
Composing after native training gained only +0.0041 ± 0.0030 scaled/e over
the native state itself (mean of native_native - native_composed), i.e. the
F-091 pattern reproduced qualitatively: the map adds little once the inner
state is trained natively, while end-to-end training finds a slightly lower
composed state.
In physical units at rs=10 the diff is -73 ± 27 µHa/e equivalent; that
magnitude is an artifact of the toy scale/convergence and is NOT a prediction
for 26e rs 42/50, where F-091 gains were ~0. They differ because here the
inner state is small, briefly trained, and the outer amplitude is strong.

## Caveats / retry condition
N=10, rs=10, one map family, 250 steps, gradient subset 64. The real
question — end-to-end through the actual 16-step map on the 26e rs 42/50
neural states — remains open and needs the real checkpoints/code. This
result says the mechanism can matter when the outer terms are strong enough
that native training double-counts them; it does not estimate the real gain.
No PR: no real-cell state was improved.

Files: o17.py (model/checks), run_experiment.py (pilot+arms), results.json.
