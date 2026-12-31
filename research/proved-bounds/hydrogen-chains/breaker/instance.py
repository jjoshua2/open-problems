"""The benchmark's own integral routine (qrec_verify/chem.py of the public clone, read before use) on the instance files, against the author's model.integrals(name) and own unscreened integrals;
restricted and unrestricted Hartree-Fock against the published rows.  python3 instance.py"""
import csv, importlib.util, json, sys, re
import numpy as np
sys.dont_write_bytecode = True
HC = "/home/user/open-problems/research/proved-bounds/hydrogen-chains"; V = "/tmp/refqmb/verifier"
sys.path.insert(0, HC); sys.path.insert(0, HC + "/breaker")
import model, cellrun
spec = importlib.util.spec_from_file_location("chem_ref", V + "/qrec_verify/chem.py"); chem = importlib.util.module_from_spec(spec); spec.loader.exec_module(chem)
from pyscf import scf
for row in csv.DictReader(open(HC + "/floors.csv")):
    name = row["instance"].split("/")[1]; inst = json.load(open(f"{V}/instances/Hchain/{name}.json"))
    b = chem.integrals(inst); N, e0, h, eri, _ = model.integrals(name)
    da = max(abs(b["e_nuc"] - e0), abs(b["h"] - h).max(), abs(b["eri"] - eri).max())
    nm = name if "1.51178" not in name else name.replace("1.51178", repr(inst["params"]["R"]))
    _, f0, hh, g = cellrun.integrals(nm)
    do = max(abs(b["e_nuc"] - f0), abs(b["h"] - hh).max(), abs(b["eri"] - g).max())
    mol = b["mol"]; mf = scf.RHF(mol).run(conv_tol=1e-11); dm = mf.make_rdm1() / 2
    uh = scf.UHF(mol); d = np.array([dm, dm]); 
    for i in range(N): d[0][i, i] += .5 * (-1)**i; d[1][i, i] -= .5 * (-1)**i
    uh.max_cycle = 300; uh.run(d, conv_tol=1e-10)
    pub = {r["method"]: r["energy"] for r in inst["rows"] if "HF" in r["method"].upper()}
    X = b["X"]; S = mol.intor("int1e_ovlp"); w = np.linalg.eigvalsh(S)
    print(f"{name}: largest difference to the verifier's integrals: author {da:.1e}, own {do:.1e}; RHF {mf.e_tot:.5f} UHF {uh.e_tot:.5f} published {pub}; floor {float(row['floor_total']):.5f}; "
          f"least overlap {w[0]:.1e}, |X'SX - 1| {abs(X.T @ S @ X - np.eye(len(S))).max():.0e}", flush=True)
