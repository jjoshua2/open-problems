"""Energy of a t-J matrix product state summed over the symmetries of its L x W open lattice, by sampling |psi|^2 (mixed over the group, so weights are bounded).
usage: symm.py STATE.npz J START.npy(k,2n) SWEEPS_BETWEEN ROUNDS OUT.npz [noenergy]"""
import sys, time, numpy as np; from tj import Hub
S=Hub(sys.argv[1],float(sys.argv[2])); x=np.load(sys.argv[3]).astype(np.int8); gap,rounds,out=int(sys.argv[4]),int(sys.argv[5]),sys.argv[6]; en=len(sys.argv)<8
z=np.load(sys.argv[1]); L,W=int(z['L']),int(z['W']); n=L*W; site=np.arange(n).reshape(W,L)
T=[('1',site),('mx',site[::-1]),('my',site[:,::-1]),('r2',site[::-1,::-1])]+([('d',site.T),('r',site.T[::-1]),("r'",site.T[:,::-1]),("d'",site.T[::-1,::-1])] if L==W else [])
if int(z['wrap']): T=[(f'{t}{"f" if f else ""}{"x" if m else ""}',np.roll(site[::-1] if f else site,t,0)[:,::-1 if m else 1]) for m in (0,1) for f in (0,1) for t in range(W)]        # ring W, long side L
import os
if os.environ.get('SUB'): T=[t for t in T if t[0] in os.environ['SUB'].split(',')]        # a subgroup, with CHI = its character
G=[t[1].ravel() for t in T]; m=len(G); idx={tuple(g):k for k,g in enumerate(G)}; mul=np.array([[idx[tuple(b[a])] for b in G] for a in G])      # x.g[i]=x[g[i]]
def act(x,g):                                              # new configuration y[i]=x[g[i]], with the sign of putting each spin's electrons back in order
    y=np.concatenate([x[:,:n][:,g],x[:,n:][:,g]],1); inv=np.argsort(g); s=np.ones(len(x))
    for k,c in enumerate(x):
        for part in (c[:n],c[n:]):
            p=inv[np.flatnonzero(part)]; s[k]*=1-2*(int((p[:,None]>p[None,:])[np.triu_indices(len(p),1)].sum())%2)
    return y,s
r=np.random.default_rng(5); A,E=[],[]; nb=np.array([(a,b) for a in range(n) for b in ([a+1] if (a+1)%L else [])+([a+L] if a+L<n else [])]); la,_=S.logpsi(x,True); assert la.min()>-500; t0=time.time()
def sweep():
    global x,la
    for _ in range(n):
        y=x.copy(); e=nb[r.integers(len(nb),size=len(x))]; far=r.random(len(x))<.25; e[far]=np.sort(r.integers(n,size=(far.sum(),2)),1); k=np.arange(len(x))
        for o in (0,n): y[k,o+e[:,0]],y[k,o+e[:,1]]=x[k,o+e[:,1]],x[k,o+e[:,0]]
        lb,_=S.logpsi(y,True); ok=np.log(r.random(len(x)))<2*(lb-la); x[ok]=y[ok]; la[ok]=lb[ok]
for q in range(rounds):
    for _ in range(gap if q else 0): sweep()
    a,e=np.empty((m,len(x))),np.empty((m,len(x)))
    for k,g in enumerate(G):
        y,s=act(x,g); l,sg=S.logpsi(y); a[k]=s*sg*np.exp(np.maximum(l-la,-600.)); e[k]=np.where(l>-500,S.eloc(y),0.) if en else 0
    A.append(a); E.append(e); aa,ee=np.concatenate(A,1),np.concatenate(E,1); N=aa.shape[1]; w=(aa**2).mean(0)
    Sg=np.array([(aa*aa[mul[k]]).mean(0)/w for k in range(m)]); Hg=np.array([(aa*aa[mul[k]]*ee[mul[k]]).mean(0)/w for k in range(m)])
    print(f'{N} samples {time.time()-t0:.0f}s overlaps',' '.join(f'{T[k][0]}:{Sg[k].mean():+.4f}({Sg[k].std()/N**.5*1e4:.0f})' for k in range(m)),flush=True); np.savez(out,a=aa,e=ee,x=x,mul=mul,names=[t[0] for t in T])
    if not en: continue
    base=Hg[0].mean(); chi={'mx,my +-':None}
    if os.environ.get('CHI'):
        c=np.sign(Sg.mean(1)) if os.environ['CHI']=='auto' else np.array([float(v) for v in os.environ['CHI'].split(',')]); num,den=c@Hg,c@Sg; v=num.mean()/den.mean(); err=((num-v*den)/den.mean()-(Hg[0]-base)).std()/N**.5
        print(f'   weight {den.mean()/m:.4f} energy {v:.5f} plain {base:.5f} change {v-base:+.6f}({err*1e6:.0f}) per site {(v-base)/n:+.8f}',flush=True); continue
    C=[(p,s,d) for p in (1,-1) for s in (1,-1) for d in ((1,-1) if m==8 and p==s else (0,))]
    for p,s,d in C:
        c=np.array([1,p,s,p*s]+([d,d*p,d*s,d*p*s] if m==8 else [])); num,den=c@Hg,c@Sg; v=num.mean()/den.mean(); err=((num-v*den)/den.mean()-(Hg[0]-base)).std()/N**.5
        if den.mean()/m>.02: print(f'   mx{p:+d} my{s:+d} d{d:+d} weight {den.mean()/m:.4f} energy {v:.5f} plain {base:.5f} change {v-base:+.6f}({err*1e6:.0f}) per site {(v-base)/n:+.8f}',flush=True)
