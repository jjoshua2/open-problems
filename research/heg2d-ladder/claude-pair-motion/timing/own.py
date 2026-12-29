import sys,os,time,json,numpy as np
sys.path[:0]=['../train','../square_114_P_57_57_30']
from model import make_cfg
from engine import Engine
inst=json.load(open('../square_114_P_57_57_30/instance.json')); p={k:np.asarray(v) for k,v in np.load('../square_114_P_57_57_30/params.npz').items()}
c=make_cfg(nup=57,ndn=57,layers=sum(k.startswith('ws') for k in p),K=p['u'].shape[1],npw=p['pw'].shape[0],H=p['b0'].size,rs=30.)
E=Engine(c,p,'double'); x=np.load('../square_114_P_57_57_30/checks/compare-evaluators.npz')['x'][:16]; z=np.tile(x,(8,1)); E.run(p,z,0); E.energy(p,x); r={}
t=time.time(); [E.run(p,z,0) for _ in range(20)]; r['move']=(time.time()-t)/20
t=time.time(); [E.energy(p,x) for _ in range(5)]; r['e_t']=(time.time()-t)/80
t=time.time(); E.energy(p,np.tile(x,(32,1))); r['e_t512']=(time.time()-t)/512
r['e']=np.asarray(E.energy(p,x)[0]).tolist(); json.dump(r,open('own.json','w')); print({k:r[k] for k in r if k!='e'})
