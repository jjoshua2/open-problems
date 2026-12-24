import os, sys, numpy as np
HERE=os.getcwd(); sys.path.insert(0,'../dress-3d'); os.chdir('../dress-3d')
import fn3, opt3
g=fn3.Gas(54,0.5); z=np.load(os.path.join(HERE,'ckpt/r54_0.5_b_start.npz')); P={k:z[k] for k in fn3.KEYS}
for terms in ("u h p fg fv ft fs f0", "u h p fg fv ft fs"):
    on=opt3.masks(g, terms.split()); dt,q,gain,e=opt3.step(g,P,z['x'].reshape(-1,54,3),on,damp=.1,seed=1,chains=len(z['x']))
    print(terms, 'dt finite', np.isfinite(dt).all(), 'q', q, 'gain', gain, 'max|dt|', np.nanmax(np.abs(dt)))
