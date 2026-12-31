"""TeNPy pickle of inf.py to plain arrays: python export.py STATE.pkl CELL.npz VERIFIER"""
import pickle, sys; import numpy as np
sys.path.insert(0, sys.argv[3])
from adapters.mps_tenpy import _kind, _labels
psi = pickle.load(open(sys.argv[1], "rb"))
out = {f"B{i}": psi.get_B(i).transpose(["vL", "p", "vR"]).to_ndarray()[:, [s.state_labels[l] for l in _labels(s, _kind(s))], :]
       for i, s in enumerate(psi.sites)}
np.savez_compressed(sys.argv[2], schmidt=np.asarray(psi.get_SL(0)), **out)
