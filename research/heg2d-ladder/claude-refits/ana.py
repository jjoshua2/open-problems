import numpy as np, eg, glob, sys
iu=np.triu_indices(eg.NF)
def load(dirs,params=None):
    A={}
    for w0,D in enumerate(dirs):
        L=np.concatenate([np.load(f)['lp'] for f in sorted(glob.glob(D+'/b*.npz'))]); keep=~((L[4:]==L[:-4]).any(0)); print(D,'walkers dropped as stuck at the start:',int((~keep).sum())) if not keep.all() else None
        for f in sorted(glob.glob(D+'/b*.npz')):
            z=np.load(f); T,W=z['V'].shape
            for q in [q for q in ('V','h','l','oe','dEe','G','lp','X') if q in z]: A.setdefault(q,[]).append(z[q][:,keep].reshape((-1,)+z[q].shape[2:]))
            A.setdefault('w',[]).append(np.tile(np.arange(W)[keep]+1000*w0,T))
    A={q:np.concatenate(v) for q,v in A.items()}; n=len(A['V']); G=np.zeros((n,eg.NF,eg.NF)); G[:,iu[0],iu[1]]=A['G']; G[:,iu[1],iu[0]]=A['G']; A['G']=G; return A
def groups(w): return np.unique(w,return_inverse=True)[1]
def rew(A,E,dl,gi):  # weighted mean, jackknife over walkers
    r=np.exp(2*(dl-dl.max())); K=gi.max()+1; a=np.bincount(gi,r*E,K); b=np.bincount(gi,r,K); m=a.sum()/b.sum(); j=(a.sum()-a)/(b.sum()-b); return m,((K-1)/K*((j-j.mean())**2).sum())**.5,r.sum()**2/(r**2).sum()/len(r),j
def scan(g,A,ref,cs,names):
    gi=groups(A['w']); E0,l0=g.energy(A,ref); m0,s0,_,j0=rew(A,E0,0*l0,gi); print(f'samples {len(E0)} walkers {gi.max()+1} reference {m0:.2f} +- {s0:.2f} sd {E0.std():.1f}')
    for c,nm in zip(cs,names):
        E,l=g.energy(A,c); m,s,ess,j=rew(A,E,l-l0,gi); K=len(j); dj=j-j0; ds=((K-1)/K*((dj-dj.mean())**2).sum())**.5; print(f'{nm:28s} E {m:10.2f} +- {s:5.2f}  diff {m-m0:+8.2f} +- {ds:5.2f}  ESS {ess:.3f}')
if __name__=='__main__':
    rs=float(sys.argv[1]); g=eg.load(rs); g.layer(1.5); A=load(sys.argv[2:]); f=g.coef; 
    cs=[f(p) for p in eg.PW]; nm=[f'p={p}' for p in eg.PW]; b=g.base.copy(); cs.append(b); nm.append('no amplitude layer')
    scan(g,A,f(),cs,nm)
