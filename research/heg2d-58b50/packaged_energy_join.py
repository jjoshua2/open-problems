# joins pack_is.py parts; the refit's local energy, known on many more samples, serves as control variate
import numpy as np,glob,sys
P=sorted(glob.glob('/home/user/r58/pack_f*_*.npz'));e=[];r=[];c=[];D=[];ER=[]
for q in P:
    z=np.load(q);d=z['d'];w=np.exp(d-d.max());p=w/w.sum();part=int(q.split('_')[-1][:-4]);n=int(z['ct'].sum());u=(np.random.default_rng(part).random()+np.arange(n))/n;uq,ct=np.unique(np.searchsorted(np.cumsum(p),u).clip(0,len(p)-1),return_counts=True);assert (ct==z['ct']).all()
    e.append(z['e']);r.append(z['E'][uq]);c.append(ct);D.append(d);ER.append(z['E'])
e,r,c,D,ER=map(np.concatenate,(e,r,c,D,ER))
if len(sys.argv)>1: Q=[np.load(q) for q in sorted(glob.glob('/home/user/r58/allw_*.npz'))];D=np.concatenate([q['d'] for q in Q]);ER=np.concatenate([q['E'] for q in Q])
W=np.exp(D-D.max());pr=W/W.sum();mr=pr@ER;sr=np.sqrt(pr**2@(ER-mr)**2);q=c/c.sum();b=np.cov(e,r,aweights=q)[0,1]/np.cov(r,aweights=q)
f=e-b*r;m=q@e;s=np.sqrt(q**2@(e-m)**2);mf=q@f;sf=np.sqrt(q**2@(f-mf)**2);print('unique',len(e),'plain',m.round(2),'+-',s.round(2),'| corr',np.corrcoef(e,r)[0,1].round(3),'beta',b.round(2),'refit energy under packaged weight',mr.round(2),'+-',sr.round(2),'| with control',(mf+b*mr).round(2),'+-',np.hypot(sf,b*sr).round(2),'ESS',(1/(pr@pr)).round(0),'of',len(D))
