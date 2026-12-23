# N-05: Lanczos step on 6x32 conditioned propagator backflow (#178 host)

Host: entry state at dbc56d4, E/site -0.754454(50) claimed in #178.
Dressed state: psi_L(x) = psi(x) * (1 - a*(Eloc(x)-E)), E = host mean.

## Gain (48 archived host configs, exact connected-config local energies via cbf engine)
- Host on these 48: E/site -0.754341, eloc std 1.988 total, Var = mu2 = 3.869, mu3 = 41.6 (jackknife SE 78, unresolved).
- Connected-config check: sum h*r + U*ndouble reproduces engine eloc to 3.9e-11.
- Reweighted dressed energy gain per site (paired jackknife SE):
  a=0.01: 0.000429 +- 0.000216; a=0.02: 0.000813 +- 0.000428;
  a=0.03: 0.001153 +- 0.000636; a=0.05: 0.001695 +- 0.001037;
  a=0.08: 0.002164 +- 0.001592; a=0.10: 0.002251 +- 0.001925.
- Sign of small-a gain is guaranteed (dE/da = -2 Var); magnitude at a=0.05 is
  ~0.0017/site, comparable to PR #28's 0.0008/site on 6x48. 48 configs only;
  no direct dressed sampling run.

## Cost blocker (why #178 was not updated)
- Verifier scoring: ~131072 samples/measurement, 4 h cap (PR #28 calibration:
  2.2-2.4 h on one H100 for a simpler host with custom CuPy kernels).
- Each sample's local energy needs ~460 connected log-psi calls: >= 60M calls.
- Naive JAX state: log-psi_L(x) needs Eloc_host(x) = 460 host log-psi evals,
  so ~460x the host entry cost per call (~1100 h by PR #28 flop calibration).
- Fast cbf move-determinant algorithm (~32x32 determinant per hop, cached
  T = Phi M^-1) is ~20M flops per log-psi_L call in fp64, still ~10 h estimated,
  and no GPU/JAX port of it exists; fp32 port unproven on precision gates.
- Here on CPU: dressed local energy 7-11 s/config (cbf evaluate of ~460
  connected configs); host JAX log-psi ~100/s batched.

## Verdict
Negative for submission now: gain likely ~0.001-0.002/site but no verifier-feasible
state implementation. Retry when a GPU port of the cbf eloc kernel exists
(then re-measure gain directly with dressed sampling, a ~ 0.03-0.05), or distill
the factor into a local amplitude term (cost = host cost, partial gain).
