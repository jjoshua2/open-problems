"""Does a pair state want an order it doesn't have?  python wrongphase.py state [samples per chain]
For each momentum: factor exp(a |A|^2 / N), A = strongest spin pattern there (or D = sum w_b Sz_i Sz_j, strongest bond pattern), energy gain by reweighting samples of the state."""
import sys, numpy as np, vmcgap, big, vmc_soft as V, pair
D='/home/user/pair2/research/lattice-energy-factor/data/'
def factor(name,c):
    """the entry's factor (t, m, q) if the name ends in +F, else none.  Dirac states: q = 1.5 x median R, t = 0.3"""
    if not name.endswith('+F'): return None
    import json,os
    if name.startswith('dirac'):
        _,o,_,_=c.run(c.start(32,3),pair.HOST,3,200,40,3,0,mode=0); return pair.factor(.3,o[...,0].mean(),1.5*float(np.median(o[...,1])))
    n=name[:-2]; r=json.load(open(D+n+'.json')); return pair.factor(r['t'],r['m'],r['q'])
def samples(c,count,chains=32,seed=21,tw=None):
    N=c.N; f=c.f+1e-7*np.random.default_rng(0).standard_normal(c.f.shape)*np.abs(c.f).max(); c.f=np.ascontiguousarray(f)
    x=c.run(c.start(chains,seed),pair.HOST,seed,300,1,1,0,mode=0)[0]; tw0=pair.HOST if tw is None else tw
    x,o,a,xs=c.run(x,tw0,seed+1,100,count,3,0,mode=0 if tw is None else 1); X=np.ascontiguousarray(xs.reshape(-1,N))
    r=V.dressed(N,c.bi,c.bj,c.J,c.f,tw0,X); s=X*.5; ss=s[:,c.bi]*s[:,c.bj]; return s,ss<0,.5*c.J*r,(ss*c.J).sum(1),ss+.5*r
def gain(O,dO,hr,dg,chains,N,cap=.25):
    """best a over a grid -> gain per site, its error, growth of <O>, effective sample share"""
    n=len(O)//chains; E0=dg+hr.sum(1); best=None; sd=O.std()+1e-12
    def en(a):
        w=np.exp(2*a*(O-O.mean())); e=dg+(hr*np.exp(np.clip(a*dO,-30,30))).sum(1); W=w.reshape(chains,n).sum(1); return w,(w*e).reshape(chains,n).sum(1),W
    B=E0.reshape(chains,n).sum(1)
    for a in np.array([-.6,-.3,-.15,-.05,.05,.15,.3,.5,.75,1.,1.4])/(2*sd):
        w,e,W=en(a); ess=w.sum()**2/(w*w).sum()/len(w)
        if ess<cap: continue
        g=B.sum()/len(O)-e.sum()/W.sum()
        if best is None or g>best[0]:
            j=np.array([(B.sum()-B[i])/(len(O)-n)-(e.sum()-e[i])/(W.sum()-W[i]) for i in range(chains)]); best=(g,np.sqrt((chains-1)/chains*((j-j.mean())**2).sum()),(w*O).sum()/w.sum()/O.mean(),ess,a)
    return best
def test(name,count=250,chains=32):
    c,ext,nbas=vmcgap.load(name.removesuffix('+F')); N=c.N; s,anti,hr,dg,q=samples(c,count,chains,tw=factor(name,c)); ks,P,nt=big.blocks(N,c.bi,c.bj,ext,nbas); E=(dg+hr.sum(1)); out=[]
    C=s.T@s/len(s); qc=q-q.mean(0); D0=qc.T@qc/len(q); si,sj=s[:,c.bi],s[:,c.bj]
    for kk,k in enumerate(ks):
        if tuple((-k)%np.array(ext))<tuple(k): continue
        for ch in 'TS':
            p=P(kk,ch); M=p@(C if ch=='T' else D0)@p.conj().T
            if ch=='T' and not k.any(): 
                if len(M)==1: continue
                z=np.ones(len(M))/len(M)**.5; Q=np.eye(len(M))-np.outer(z,z); M=Q@M@Q
            for v in (np.linalg.eigh(M)[1].T if ch=='S' and not k.any() else np.linalg.eigh(M)[1][:,-1:].T):   # every bond pattern at k = 0, the strongest one elsewhere
              u=p.conj().T@v
              if ch=='T': A=s@u; dA=np.where(anti,-2*si*u[c.bi]-2*sj*u[c.bj],0)
              else:
                  W=np.zeros((N,N),complex); np.add.at(W,(c.bi,c.bj),u); np.add.at(W,(c.bj,c.bi),u); h=s@W; A=(si*sj)@u; w=W[c.bi,c.bj]; m=A.mean(); A=A-m
                  dA=np.where(anti,-2*si*(h[:,c.bi]-w*sj)-2*sj*(h[:,c.bj]-w*si),0)
              O=np.abs(A)**2; dO=np.abs(A[:,None]+dA)**2-O[:,None]; g=gain(O,dO,hr,dg,chains,N)
              if g: out.append((ch,tuple(int(t) for t in k),g,O.mean()))
    print(f"{name} N={N} e={E.mean()/N:.5f}")
    # order the state already has inside its unit cell: mean of each bond type, with chain errors
    T=np.array([np.abs(P(0,'S')[t])>0 for t in range(nt)]); b=np.array([q[:,t].mean(1) for t in T]); m=b.mean(1); se=np.array([z.reshape(chains,-1).mean(1).std(ddof=1)/chains**.5 for z in b])
    print('   bond types: mean',round(float(m.mean()),4),'lowest',np.sort(m)[:3].round(3),'highest',np.sort(m)[-3:].round(3),'spread',round(float(m.std()),4),'typical error',round(float(se.mean()),4))
    for ch in 'TS':
        o=sorted((t for t in out if t[0]==ch),key=lambda t:-t[2][0])[:3]
        print('  ','spin' if ch=='T' else 'bond',' | '.join(f"k{t[1]} gain/N {t[2][0]/N:.5f}({t[2][1]/N:.5f}) S {t[3]:.2f} -> x{t[2][2]:.2f} ess {t[2][3]:.2f}" for t in o),flush=True)
if __name__=='__main__':
    for n in sys.argv[2:]: test(n,int(sys.argv[1]))
