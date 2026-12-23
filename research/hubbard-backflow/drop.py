"""Switch terms of a cbf state off: drop.py in.npz out.npz fm,hop,kap,star. star leaves the field with its dependence on the site alone (class averages over the neighbours) and removes ja; fm1 does the same for the spin mixing.
Train on with ttrain.py --freeze and the same names, so that everything else adapts."""
import sys, numpy as np, cbf
def drop(st, names):
    k = {q: getattr(st, q).copy() for q in cbf.KEYS[1:]}
    for n in names:
        if n == "star": k["f0"] = k["f0"].reshape(256, 4).mean(0)[np.arange(1024) & 3]; k["ja"][:] = 0
        elif n == "fm1": k["fm"] = k["fm"].reshape(256, 4).mean(0)[np.arange(1024) & 3]
        else: k[n][:] = 0
    return cbf.State(st.geo, st.N, st.Phi, U=st.U, t2=st.t2, **k)
if __name__ == "__main__": st, d = cbf.load(sys.argv[1]); drop(st, sys.argv[3].split(",") if sys.argv[3] != "none" else []).save(sys.argv[2], x=d["x"])
