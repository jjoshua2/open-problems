import sys,ctypes,os,numpy as np,pbf,fast,hubbf as H
lib=ctypes.CDLL(os.path.abspath(sys.argv[1])); st,d=pbf.load(sys.argv[2]); R=fast.Resp(st,(.4,),1); co=np.ascontiguousarray(d['coef'],np.float64)
for q in range(2):
    o=np.zeros(8); x=np.ascontiguousarray(d['x'][q]); lib.bench(ctypes.byref(R.p),H.P(co),ctypes.c_double(float(d['c0'])),H.P(x),H.P(o)); print('n %d propose %.1f us factor %.1f us rank %.1f check %.15g %.15g rebuild %.0f us'%tuple(o[:7]))
