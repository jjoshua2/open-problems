"""Projected pair states fitted for coupling families on L x M cells, then their softest patterns.
f(i,j) depends on the displacement only, with a sign on wrapping (ap = 1: antiperiodic spinons), and f(i,j) = f(j,i): an exact spin singlet, no order put in.
python fam.py family LxM param steps samples nstart  -> pairs/<name>.npz and a line in fam_results.jsonl"""
import sys, os, json, time, itertools, numpy as np; sys.path.insert(0,'/home/user/pair/research/lattice-energy-factor')
import pair, opt, big, vmc_soft as V
s3=3**.5; tri=[(1,0),(.5,s3/2)]
FAM={'square':(np.eye(2),[(0,0)],[1,2**.5]),'triangular':(tri,[(0,0)],[1,s3]),'honeycomb':(np.array(tri)*s3,[(0,0),(0,1.)],[1,s3]),'kagome':(np.array(tri)*2,[(0,0),(1,0),(.5,s3/2)],[1,s3]),
     'hcj23':(np.array(tri)*s3,[(0,0),(0,1.)],[1,s3,2]),'sqj3':(np.eye(2),[(0,0)],[1,2])}   # every shell after the first has the coupling param
def cell(fam,ext,par):
    A,B,D=FAM[fam]; A=np.array(A,float); B=np.array(B,float); cells=list(itertools.product(*map(range,ext))); pos=np.array([np.array(c)@A+t for c in cells for t in B]); N=len(pos); b=[];J=[]
    for d,j in [(D[0],1.)]+[(d,par) for d in D[1:]]:
        for k in itertools.product((-1,0,1),repeat=2):
            r=np.linalg.norm(pos[None]-pos[:,None]+np.array(k)*np.array(ext)@A,axis=-1); I,Q=np.nonzero(np.abs(r-d)<1e-6)
            for i,q in zip(I,Q):
                if i<q: b.append((i,q)); J.append(j)
    o=sorted(range(len(b)),key=lambda t:(b[t],-J[t])); return N,[b[t] for t in o],np.array([J[t] for t in o]),cells,len(B)
def classes(cells,ext,nb,ap):
    N=len(cells)*nb; C=np.array(cells); code={}; cls=-np.ones((N,N),np.int32); sg=np.ones((N,N)); e=np.array(ext); ap=np.array(ap)
    def canon(d,a,b):
        w=d%e; s=(-1)**int((((d-w)//e)*ap).sum()); m=(-d)%e; s2=s*(-1)**int((((-w-m)//e)*ap).sum())   # f(j,i): displacement -w, wrapped to m
        k1=(tuple(w),a,b); k2=(tuple(m),b,a)
        if k1==k2 and s!=s2: return None,0
        return (k1,s) if k1<=k2 else (k2,s2)
    for i in range(N):
        for j in range(N):
            k,s=canon(C[j//nb]-C[i//nb],i%nb,j%nb)
            if k is None: sg[i,j]=0; continue
            cls[i,j]=code.setdefault(k,len(code)); sg[i,j]=s
    return cls,sg,len(code)
def bcs(N,b,J,ext,cells,nb,ap,rng):
    """pair function of a random nearest-neighbour hopping + pairing mean field"""
    C=np.array(cells); e=np.array(ext); h=np.zeros((N,N)); D=np.zeros((N,N)); amp={}
    for (i,j),jj in zip(b,J):
        d=C[j//nb]-C[i//nb]; w=(d+e//2)%e-e//2; s=(-1)**int((((d-w)//e)*np.array(ap)).sum()); k=min((tuple(w),i%nb,j%nb),(tuple(-w),j%nb,i%nb)); near=jj==1.
        if k not in amp: amp[k]=((1. if near else 0.),(rng.choice([-1,1])*(rng.uniform(.3,1.5)) if near else .3*rng.standard_normal()))
        t,q=amp[k]; h[i,j]-=t*s;h[j,i]-=t*s;D[i,j]+=q*s;D[j,i]+=q*s
    h-=np.eye(N)*np.trace(h)/N; w,U=np.linalg.eigh(np.block([[h,D],[D,-h]])); W=U[:,N:]; u,v=W[:N],W[N:]; return v@np.linalg.pinv(u,rcond=1e-6)
def fit(fam,ext,par,steps,S,seed=0,ntry=12,x0=None):
    rng=np.random.default_rng(seed); N,b,J,cells,nbas=cell(fam,ext,par); c=pair.Cell(N,b,1.,np.zeros((N,N))); c.J=J.copy(); T=[]
    for ap in ((0,1),(1,1),(1,0),(0,0)):
        cls,sg,K=classes(cells,ext,nbas,ap)
        for t in range(ntry//4):
            f=bcs(N,b,J,ext,cells,nbas,ap,rng); f=(f+f.T)/2; m=(cls>=0); v=np.bincount(cls[m],(f*sg)[m],K)/np.bincount(cls[m],minlength=K); v/=np.abs(v).max(); v+=1e-3*rng.standard_normal(K)
            T.append(run(c,cls,sg,v,max(10,steps//5),S//2,seed)+(cls,sg))
    T.sort(key=lambda q:q[0]); e,v,cls,sg=T[0]; e,v=run(c,cls,sg,v,steps,S,seed+7); c.f=np.ascontiguousarray(np.where(cls>=0,v[cls]*sg,0.)); return c,e/N,nbas,[q[0]/N for q in T]
def run(c,cls,sg,v,steps,S,seed,rate=.06,eps=1e-3,chains=16):
    N=c.N; K=len(v); x=c.start(chains,seed); T=max(1,S//chains); H=[];A=[]
    cl=np.ascontiguousarray(cls.ravel()); s1=np.ascontiguousarray(sg.ravel())
    for it in range(steps):
        c.f=np.ascontiguousarray(np.where(cls>=0,v[cls]*sg,0.)); x,o,a,xs=c.run(x,pair.HOST,1000*seed+it,60 if it==0 else 3,T,2,0); e=o[...,0].ravel(); X=np.ascontiguousarray(xs.reshape(-1,N)); O=np.empty((len(X),K)); pair._l.derivs(N,c.f,K,cl,s1,len(X),X,O)
        if not np.isfinite(e).all() or not np.isfinite(O).all(): return 1e9,v
        ok=np.abs(e-np.median(e))<20*np.median(np.abs(e-np.median(e)))+1e-9; v=v+opt.sr(O[ok],e[ok],rate,eps); v=v/np.abs(v).max(); H.append(e[ok].mean()); 
        if it>=steps*.7: A.append(v)
    return float(np.mean(H[int(steps*.7):])),np.mean(A,0)
def measure(c,ext,nbas,count=2000,seed=5,cut=1e-3):
    N,nb=c.N,len(c.bi); f=c.f+1e-7*np.random.default_rng(0).standard_normal(c.f.shape)*np.abs(c.f).max()
    x,G0,G1=V.sample(N,c.bi,c.bj,c.J,f,chains=32,count=count,thin=2,burn=300,seed=seed); good=np.isfinite(G1).all((1,2)); G0,G1=G0[good],G1[good]
    ks,P,nt=big.blocks(N,c.bi,c.bj,ext,nbas); full,out=big.scan(G0,G1,nb,ks,P,cut); e=G1[:,0,0]/N; r=dict(e=float(e.mean()),se=float(e.std(ddof=1)/len(e)**.5),chains=int(good.sum()))
    for ch in 'ST':
        o=min((o for o in out if o[0]==ch),key=lambda o:o[2]); r[ch]=dict(k=o[1],omega=o[2],se=o[3],chi=max(q[6] for q in out if q[0]==ch))
    r['ratio']=r['S']['omega']/r['T']['omega']; return r,out,(G0.mean(0),G1.mean(0))
if __name__=='__main__':
    fam,ext,par,steps,S=sys.argv[1],tuple(map(int,sys.argv[2].split('x'))),float(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]); os.makedirs('pairs',exist_ok=True); t0=time.time()
    c,e,nbas,tr=fit(fam,ext,par,steps,S,0,int(sys.argv[6])); print(fam,ext,par,f'fit {e:.5f} starts',np.round(tr,4),f'{time.time()-t0:.0f}s',flush=True)
    np.savez(f'pairs/{fam}_{ext[0]}x{ext[1]}_{par}.npz',f=c.f); r,_,_=measure(c,ext,nbas); r.update(family=fam,ext=ext,param=par,N=c.N)
    open('fam_results.jsonl','a').write(json.dumps(r)+'\n'); print(json.dumps(r),f'{time.time()-t0:.0f}s')
