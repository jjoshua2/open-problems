# long identical-chain test at the production step sizes: python t_lf2.py CELL NU:ND RS STEP0 STEP1 [NW] ; run once per SJB, compares with the first result
import sys,time,ctypes,os,numpy as np,heg,export
from heg import lib,P,D
c,u,rs=sys.argv[1:4]; n=tuple(int(v) for v in u.split(':')); g,th,z=export.load(f'runs/h{c}_{rs}.npz',n,float(rs)); export.params(g,th); tag=os.path.basename(os.environ['SJB'])[:-3]; o={}
for start in ('eq','rand'):
    for mode,k,st in ((0,1500,float(sys.argv[4])),(1,6000,float(sys.argv[5]))):
        x=np.ascontiguousarray(z['X'][20:28].copy() if start=='eq' else g.uniform(8,9)); la=np.zeros(8); a=np.zeros(8); t=time.time(); lib.metro(8,P(x),P(la),k,D(st),mode,ctypes.c_uint64(123),P(a)); m=np.zeros(3); hasattr(lib,'mstat') and lib.mstat(P(m)); o[f'{start}{mode}x']=x; o[f'{start}{mode}l']=la; print(tag,c,rs,start,mode,f'{time.time()-t:.0f}s acc {a.mean():.2f} recomputed {m[1]/max(m[0],1):.3f} max single-double {m[2]:.1e}',flush=True)
f=f'/tmp/L_{c}_{rs}.npz'
if tag=='libsjb_lu': np.savez(f,**o)
else:
    r=np.load(f); print(c,rs,{k:'identical' if np.array_equal(o[k],r[k]) else f'{abs(o[k]-r[k]).max():.1e}' for k in o})
