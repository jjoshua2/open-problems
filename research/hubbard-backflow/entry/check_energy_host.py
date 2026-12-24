"""Local energies of the engine against the verifier's Hamiltonian, every connected configuration, log psi from the compiled host state.
Run in the verifier's folder and environment: check_energy_host.py entry_dir n"""
import sys, os, json, numpy as np
sys.path[:0] = [".", os.path.join(os.path.dirname(os.path.abspath(__file__)), "wide")]; HS = __import__(os.environ.get("HOST", "cbf_host_state"))
from qrec_verify import hamiltonians as Hm
d, n = sys.argv[1], int(sys.argv[2]); inst = json.load(open(f"{d}/instance.json")); system = Hm.build(inst); f = HS.build(f"{d}/state.npz"); z = np.load(f"{d}/configs.npz"); H = system.hamiltonian if hasattr(system, "hamiltonian") else next(v for v in vars(system).values() if hasattr(v, "get_conn_padded"))
for k in range(n):
    x = z["x"][k:k + 1]; xp, m = H.get_conn_padded(x); xp = np.asarray(xp).reshape(-1, x.shape[1]); m = np.asarray(m).ravel(); use = m != 0; e = (m[use] * np.exp(f(xp[use]) - f(x)[0])).sum(); print(d.split("/")[-1], "verifier", e, "engine", z["eloc"][k], "difference", abs(e - z["eloc"][k]), "connected", use.sum())
l = f(z["x"]); print("log psi, largest difference", np.abs(np.exp(l - z["logpsi"]) - 1).max())
