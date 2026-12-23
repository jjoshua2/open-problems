"""Local energies of the C++ engine against the official verifier's Hamiltonian and generic estimator, on sampled configurations.
Run in the verifier's folder and environment: check_energy.py entry_dir n"""
import sys, json, importlib.util, numpy as np
sys.path.insert(0, "."); import jax; jax.config.update("jax_enable_x64", True)
from qrec_verify import hamiltonians as Hm, score as SC
d, n = sys.argv[1], int(sys.argv[2]); inst = json.load(open(f"{d}/instance.json")); system = Hm.build(inst); sp = importlib.util.spec_from_file_location("state", f"{d}/state.py"); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
f = jax.jit(m.build(inst)); p = dict(np.load(f"{d}/state.npz")); z = np.load(f"{d}/configs.npz")
class M: apply = staticmethod(f)
e = SC.generic_local_energy(system, M, p, z["x"][:n], chunk=64); print(d.split("/")[-1], "verifier", e.real[:3], "engine", z["eloc"][:3], "largest difference", np.abs(e - z["eloc"][:n]).max())
