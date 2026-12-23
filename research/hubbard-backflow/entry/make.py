"""Stand-alone verifier package from a trained state: make.py state.npz outdir  (writes state.npz, host_state.py, pbf_host.cpp)"""
import os, sys, numpy as np; h = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(h)); import pbf
st, _ = pbf.load(sys.argv[1]); o = sys.argv[2]; os.makedirs(o, exist_ok=True); g = st.geo
np.savez_compressed(os.path.join(o, "state.npz"), L=g.L, N=np.array(st.N), U=st.U, lattice=np.array([g.lx, g.ly]), stripe_period=g.lam, nn=g.nn, nb=g.nb, nbB=g.nbB, mix=g.mix, Phi_up=st.Phi[0], Phi_dn=st.Phi[-1], **{q: getattr(st, q) for q in st.KEYS})
c = open(os.path.join(h, "..", "host.cpp")).read().replace('#include "pbf.cpp"\n', open(os.path.join(h, "..", "pbf.cpp")).read()); open(os.path.join(o, "pbf_host.cpp"), "w").write(c); open(os.path.join(o, "host_state.py"), "w").write(open(os.path.join(h, "host_state.py")).read())
