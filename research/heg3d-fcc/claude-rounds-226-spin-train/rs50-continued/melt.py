# melt.py STATE.npz MOVES SEED: 16 starts with 20 electrons squeezed to 0.6, 0.4, 0.25, 0.12 (as in starts.py), plain moves; follows log|psi| of each until all come apart
import sys,time; sys.path[:0]=['/home/claude/rold/qmbl-gas-rounds-spin/train']
from train import *
s,inst,p=load(sys.argv[1]); T=int(sys.argv[2]); r=np.random.default_rng(int(sys.argv[3])); E=Engine(inst,p,'double'); n,rs,D,c=E.n,E.rs,E.dim,E.cell; N,k=16,20; t0=time.time()
ref=E.run(p,s['x'][:256],0)[0]; f=np.array([.6,.4,.25,.12])[np.arange(N)%4]; X=np.resize(s['x'],(N,n*D)).reshape(N,n,D)/rs
for i in range(N):
    o=X[i,r.integers(n)].copy(); d,r2=c.nearest(X[i]-o,np); j=np.argsort(r2)[:k]; X[i,j]=o+d[j]*f[i]+r.normal(size=(k,D))*.02
x=X.reshape(N,-1)*rs; l=E.run(p,x,0)[0]; step=np.full(N,.02*rs); cut=ref.min()-3*ref.std(); top=l.copy(); print('ordinary %.1f +- %.1f, largest %.1f, cut %.1f'%(ref.mean(),ref.std(),ref.max(),cut),flush=True)
def nb(x): return ((c.nearest(x.reshape(N,n,1,D)/rs-x.reshape(N,1,n,D)/rs,np)[1]<1).sum(-1)-1).max(1)
for it in range(40,T+1,40):
    got=np.zeros(N)
    for _ in range(40):
        y=x+step[:,None]*r.normal(size=x.shape); ln=E.run(p,y,0)[0]; ok=np.log(r.uniform(size=N))<2*(ln-l); x,l=np.where(ok[:,None],y,x),np.where(ok,ln,l); top,got=np.maximum(top,l),got+ok/40
    step=np.clip(step*np.exp(1.5*(got-.4)),1e-4*rs,.3*rs); low=l<cut
    if it%1000==0 or it==40 or not low.any(): print(it,'far below',int(low.sum()),[(float(a),round(float(b)),int(m),round(float(q/rs),4)) for a,b,m,q in zip(f[low],l[low],nb(x)[low],step[low])],'highest-largest ordinary %.1f t %.0f'%(top.max()-ref.max(),time.time()-t0),flush=True)
    if not low.any(): break
