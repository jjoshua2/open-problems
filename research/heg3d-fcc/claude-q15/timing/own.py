# python own.py CELL NU:ND RS SAMPLES.npz OUT.json : the same with our C++ kernels, 4 threads
import sys,time,json,ctypes,numpy as np
import os; H=os.getcwd()+'/'; os.chdir('..'); sys.path[:0]=[os.getcwd(),os.getcwd()+'/pkg']; import export,heg; from heg import lib,P,D
c,u,rs,s,out=sys.argv[1:6]; g,th,_=export.load(f'runs/h{c}_{rs}.npz',tuple(int(v) for v in u.split(':')),float(rs)); export.params(g,th); x=np.ascontiguousarray(np.load(s)['x'][:16]); z=np.ascontiguousarray(np.tile(x,(8,1))); n=g.n; r={}
def mv(m,k): y=z.copy(); l=np.zeros(128); a=np.zeros(128); t=time.time(); lib.metro(128,P(y),P(l),k,D(1.),m,ctypes.c_uint64(1),P(a)); return (time.time()-t)/k
mv(0,2); r['move_all']=mv(0,40); r['move_one']=mv(1,4*n)
big=np.ascontiguousarray(np.tile(x,(32,1))); g.measure(x); t=time.time(); g.measure(big); r['e_t512']=(time.time()-t)/512; r['e']=(g.measure(x)['E']*n/1e6).tolist(); json.dump(r,open(H+out,'w')); print({k:v for k,v in r.items() if k!='e'})
