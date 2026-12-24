import numpy as np, itertools, time, sys, json
sys.path.insert(0,'/home/claude/verifier')
from eng import Eng
E=Eng('h4.npz'); n=E.n
o=list(itertools.combinations(range(n),2)); occ=np.zeros((len(o),n),np.int8)
for i,c in enumerate(o): occ[i,list(c)]=1
x=np.concatenate([np.repeat(occ,len(o),0),np.tile(occ,(len(o),1))],1)
t=time.time(); la,sg,_=E.run(x,False); print('norm',np.exp(2*la[la>-600]).sum(),time.time()-t)
t=time.time(); la,sg,e=E.run(x); w=np.exp(2*la)*(la>-600); print('energy',(w*e).sum()/w.sum(),'var',(w*(e-(w*e).sum())**2).sum(),time.time()-t)
# against NetKet's operator, random weighted samples
from qrec_verify import chem
hi,H,g,I,p=chem.build(json.load(open('h4.json')))
r=np.random.default_rng(0); s=r.choice(len(x),200,p=w/w.sum()); s2=np.flatnonzero((la>-20)&(la<-12)); s=np.concatenate([s,r.choice(s2,100)])
xp,m=H.get_conn_padded(x[s]); xp,m=np.asarray(xp),np.asarray(m); a,b,_=E.run(xp.reshape(-1,2*n),False)
v=(m*(np.exp(a.reshape(m.shape)-la[s][:,None])*b.reshape(m.shape)*sg[s][:,None])).sum(1); print('largest difference', abs(v-e[s]).max(), abs(v[:200]-e[s[:200]]).max(), m.shape)
