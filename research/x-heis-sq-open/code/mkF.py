import numpy as np, sys
sys.path.insert(0,'/workspace/x_j1j2_open144_p400/work/research/x-j1j2-open144-p400/code')
import obcs2
L=int(sys.argv[1])
for d in [float(x) for x in sys.argv[2:]]:
    F,_=obcs2.fbcs(L,L,False,d=d,dxy=0.0)
    path=f'/workspace/x_heis_sq_open/runs/F{L}_d{d}.bin'
    np.asarray(F,np.float64).tofile(path)
    print('saved', path, F.shape, float(np.max(np.abs(F))), flush=True)
