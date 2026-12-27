"""python pack.py host.npz numbers.json out.npz     one file per state: cell name, f, configurations x, factor numbers tw (t, m, q, s, w, first-stage t, guide, k)"""
import sys, json, numpy as np
z = np.load(sys.argv[1]); r = json.load(open(sys.argv[2])); x = np.load(sys.argv[2].replace(".json", "_x.npz"))["x"]; np.savez_compressed(sys.argv[3], name=r["cell"], f=z["f"], x=x, tw=r["tw"])
