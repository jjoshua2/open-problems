"""Carry a cbf state to a longer cell with any electron number: carry.py in.npz out.npz ly nel [t2]. Shows the occupations of the cut projector around the new filling and the momenta along x they sit at."""
import sys, numpy as np, cbf, cbf_transfer as T
import widen
def carry(st, ly, nel, t2=None):
    N0 = st.N; g = st.geo; r = nel * g.L / (g.lx * ly); st2 = st
    M = g.lx * ly; keep = st.N; st2.N = nel * g.L // M if (nel * g.L) % M == 0 else st.N
    import types; s = extend(st2, ly, nel); s.t2 = st.t2 if t2 is None else t2; return s
def extend(st, ly, nel):
    """cbf_transfer.extend with the electron number given"""
    src = open(T.__file__).read()
    ns = {}; exec(compile(src.split("if __name__")[0].replace("N = st.N * M // L", f"N = {nel}").replace("e[N - 2:N + 2]", "e[N - 6:N + 6]"), T.__file__, "exec"), ns); return ns["extend"](st, ly)
if __name__ == "__main__":
    st, _ = cbf.load(sys.argv[1]); s = carry(st, int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]) if len(sys.argv) > 5 else None); print("per momentum along x and 16 rows", widen.filling(s).round(3)); s.save(sys.argv[2], it=0)
