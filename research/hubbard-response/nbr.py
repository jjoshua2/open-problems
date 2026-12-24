"""nbr.py state.npz samples.npz|- out.npz n0 n1: neighbours' ratios and a(x') for psi = psi0 G(a)"""
import sys,ctypes,os,numpy as np,pbf,fast,hubbf as H
lib=ctypes.CDLL(os.path.abspath("libnbr.so")); C,D,P=ctypes.c_int,ctypes.c_double,H.P
st,d=pbf.load(sys.argv[1]); R=fast.Resp(st,(.4,),1); z=np.load(sys.argv[2]); x=z["x"][int(sys.argv[4]):int(sys.argv[5])].astype(np.int8); x=np.ascontiguousarray(x); n=len(x); mx=8*x.shape[1]//2+64
cnt=np.zeros(n,np.int32); a0=np.zeros(n); U=np.zeros(n); r=np.zeros((n,mx)); an=np.zeros((n,mx)); co=np.ascontiguousarray(d["coef"],np.float64)
lib.fnbr(ctypes.byref(R.p),P(co),D(float(d["c0"])),C(n),P(x),C(mx),P(cnt),P(a0),P(U),P(r),P(an)); m=cnt.max(); print("max neighbours",m,mx); np.savez(sys.argv[3],cnt=cnt,a0=a0,U=U,r=r[:,:m].astype(np.float32),an=an[:,:m].astype(np.float32),c0=float(d["c0"]))
