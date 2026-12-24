"""python physics_check.py N rs state.npz : compare engine (dress-3d C++) and JAX (jstate3) local energies with the
verifier's own local-energy estimator (qrec_verify.continuum) on the same configurations. Total energies in hartree."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D3 = os.path.join(HERE, "..", "dress-3d"); V = "/workspace/x_dense_3d_14_38/verifier1143"
sys.path.insert(0, D3); sys.path.insert(0, V); sys.path.insert(0, HERE)
os.chdir(HERE)
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
import fn3, jstate3 as js, state as S
from qrec_verify import continuum as CO
N, rs, st = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
inst = json.load(open(f"/workspace/hubbard/qmbl/data/HEG3D/sc_{N}_P_{N//2}_{N//2}_{sys.argv[2]}.json"))
cell = CO.cell_from_instance(inst); ew = CO.Ewald.build(cell.A)
g = fn3.Gas(N, rs); z = np.load(st if os.path.isabs(st) else os.path.join(HERE, st)); P = {k: z[k] for k in fn3.KEYS}
rng = np.random.default_rng(7); NC = int(os.environ.get("NC", 2)); x = rng.random((NC, N, 3)) * g.C.L          # engine units (rs)
o = g.ev(P, x)
Ee = np.asarray(o["E"]) * N * 1e-6; Ve = np.asarray(o["V"]) * N * 1e-6                                         # uHa/e -> total Ha
Te = -0.5 * np.asarray(o["lap"] + o["g2"]) / rs**2; Ge = 0.5 * np.asarray(o["g2"]) / rs**2   # engine units -> Ha total
apply = S.build(inst); params = {k: jnp.asarray(np.asarray(v, float)) for k, v in P.items()}
class M:
    def apply(self, v, xb): return (lambda s, l: l + 1j * np.pi * (s < 0))(*apply(v, xb))
lf = CO.local_energy_parts_fn(M(), params, cell, ew, os.environ.get("METH", "revrev"))
Ev, Tv, Tg = [np.concatenate([np.atleast_1d(np.asarray(q)) for q in row]) for row in zip(*[lf(jnp.asarray(xx.reshape(1, -1) * rs)) for xx in x])]
Cj = js.Cell(N, rs, 10)
oj = [js.local(Cj, {k: jnp.asarray(np.asarray(P[k], float)) for k in S.KEYS}, jnp.asarray(xx)) for xx in x]
Ej = np.array([float(q["E"]) for q in oj]) * N * 1e-6; Vj = np.array([float(q["V"]) for q in oj]) * N * 1e-6
out = dict(instance=inst["instance_id"], engine_box_L_bohr=float(g.C.L * rs), verifier_box_L_bohr=float(cell.A[0, 0]),
  E_engine_minus_verifier_total_Ha=float(np.max(np.abs(Ee - Ev.real))), E_jax_minus_verifier_total_Ha=float(np.max(np.abs(Ej - Ev.real))),
  kinetic_engine_minus_verifier_total_Ha=float(np.max(np.abs((Ee - Ve) - (Tv.real)))),
  T_lap_engine_minus_verifier_total_Ha=float(np.max(np.abs(Te - Tv.real))), T_grad_engine_minus_verifier_total_Ha=float(np.max(np.abs(Ge - Tg))),
  kinetic_jax_minus_verifier_total_Ha=float(np.max(np.abs((Ej - Ve) - Tv.real))), V_engine_minus_jax_total_Ha=float(np.max(np.abs(Ve - Vj))), V_jax_per_e_uHa=list(Vj / N * 1e6), V_engine_per_e_uHa=list(Ve / N * 1e6), max_imag=float(np.max(np.abs(Ev.imag))),
  E_mean_per_e_Ha=float(Ev.real.mean() / N), engine_v0=float(g.C.v0), verifier_madelung_xi=float(ew.xi))
print(json.dumps(out, indent=1))
print("Ee", Ee, "\nEv", Ev.real, "\nEj", Ej, "\nTe", Te, "\nTv", Tv.real, "\nTg", Tg)
