"""The same state for another t': sett2.py in.npz out.npz t2 (only the Hamiltonian changes)"""
import sys, numpy as np; d = dict(np.load(sys.argv[1])); keep = {k: d[k] for k in d if k not in ("rng", "it", "v2", "prev")}; keep["t2"] = float(sys.argv[3]); np.savez(sys.argv[2], it=0, **{k: v for k, v in keep.items() if k != "it"})
