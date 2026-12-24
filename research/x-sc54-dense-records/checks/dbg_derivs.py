import os, sys, numpy as np
HERE=os.getcwd(); sys.path.insert(0,'../dress-3d'); os.chdir('../dress-3d')
import fn3, opt3
rs=float(sys.argv[1]); g=fn3.Gas(54, rs); z=np.load(os.path.join(HERE, sys.argv[2])); P={k:z[k] for k in fn3.KEYS}
x=z['x'][:32] if 'x' in z.files else g.start(32,1)
D=g.derivs(P,x); print('deriv finite', np.isfinite(D).all())
off=0
for k in fn3.KEYS:
    n=np.size(P[k]); d=D[:,off:off+n]; print(k, n, 'finite', np.isfinite(d).all(), 'nan', np.isnan(d).sum(), 'std', np.nanstd(d,0).round(4)[:8]); off+=n
