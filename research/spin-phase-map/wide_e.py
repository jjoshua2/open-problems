"""python wide_e.py count file...: energy of saved states, no factor, 32 fresh chains"""
import sys, numpy as np, wide, pair
for n in sys.argv[2:]:
    z=np.load(n); B=wide.Box(str(z['box'])); c=pair.Cell(B.N,B.b,1.,z['f'].astype(float)); x,o,a,_=c.run(np.concatenate([z['x']]*2)[:32],pair.HOST,41,150,int(sys.argv[1]),2,0,mode=0); m=pair.mean_se(o[...,0]); print(n,B.N,'%.5f(%.5f) var/N %.4f'%(m[0]/B.N,m[1]/B.N,o[...,0].var()/B.N),flush=True)
