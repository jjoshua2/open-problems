import sys,ctypes,numpy as np; sys.path.insert(0,"/tmp/w2"); import ppf,hubbf as H
l=ctypes.CDLL("./libhop_test.so"); P=H.P
for f in ("../runs/p12_f2.npz","../runs/w1610_5_f2.npz"):
    s,d=ppf.load(f); X=np.ascontiguousarray(d["x"][:8],np.int8); p=s.b.pars()
    for fl in (0,1):
        t=np.zeros(6); e=np.zeros(8); l.ptest(fl,ctypes.byref(p),P(s.F),8,P(X),P(t),P(e)); print(f,"float" if fl else "double","ms cache2 %.2f new %.2f old %.2f, largest ratio difference %.1e, rows %.0f hops %.0f"%(*(t[:3]/8*1e3),t[3],t[4]/t[5],t[5]/8))
