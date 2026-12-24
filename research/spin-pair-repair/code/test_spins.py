import numpy as np, spins as S
# free fermions 13+13: sample by position moves w/ dets in numba-free python, then resample spins; S_s must equal free formula
n=26;m=13;C=np.eye(2)*np.sqrt(np.pi*n);k=S.kset(C,m)
rng=np.random.default_rng(0);B=3000
# exact determinantal sampling (chain rule) per spin
def dpp(rng):
    X=[];L=C[0,0];V=np.zeros((m,0))
    # projection DPP with rejection
    basis=np.eye(m)
    for i in range(m):
        while True:
            x=rng.random(2)*L; f=S.orb(x[None],k)[0]
            w=basis@f; p=(w@w)/(2*m)   # bound: |f|^2 = m exactly? 1+2*(m-1)/2=m
            if rng.random()<p*2: break
        X.append(x)
        w=w/np.linalg.norm(w); # remove direction
        q,_=np.linalg.qr(np.concatenate([w[:,None],np.eye(len(w))],1)); basis=(q[:,1:].T)@basis
    return np.array(X)
X=np.array([np.concatenate([dpp(rng),dpp(rng)]) for _ in range(B)])
s0=np.concatenate([np.ones(m),-np.ones(m)]);q=S.gvec(C,4.2);u,sh=S.shells(q)
s=np.tile(s0,(B,1));A=S.sk(X,s,q)
P=S.orb(X,k)
R=np.array([S.resample(P[b],s0,3000,1.,b)[0] for b in range(B)]);R2=S.sk(X,R,q)
occ=np.concatenate([np.zeros((1,2)),k,-k]);
def s0f(Q): return 1-sum(np.min(np.linalg.norm(occ-(a+Q),axis=1))<1e-6 for a in occ)/m
for a,h in list(zip(u,sh))[:12]:
    f=A[:,h].mean(1);g=R2[:,h].mean(1); print(f'{a:.3f} exact {np.mean([s0f(z) for z in q[h]]):.4f} direct {f.mean():.4f}±{f.std()/B**.5:.4f} resampled {g.mean():.4f}±{g.std()/B**.5:.4f}')
# single swap ratio check
M=S.allswaps(P[0],m); x=P[0].copy(); x[[2,m+5]]=x[[m+5,2]]
ld=lambda P:2*(np.linalg.slogdet(P[:m])[1]+np.linalg.slogdet(P[m:])[1]); print(M[2,5],ld(x)-ld(P[0]))
