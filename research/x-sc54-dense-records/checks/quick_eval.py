import os, sys, numpy as np
HERE=os.getcwd(); sys.path.insert(0,'../dress-3d'); os.chdir('../dress-3d')
import fn3
from vmc3 import mean_se
for f in sys.argv[2:]:
    g=fn3.Gas(54,float(sys.argv[1])); z=np.load(os.path.join(HERE,f)); P={k:z[k] for k in fn3.KEYS}
    xs,_=g.sample(P, g.start(128,55), 55, 40, 20, 10, 0.05); e=g.ev(P,xs)['E']; print(f, '%.1f +- %.1f  sd %.0f  max %.3g'%(*mean_se(e), e.std(), e.max()), flush=True)
