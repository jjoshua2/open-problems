import numpy as np
rng=np.random.default_rng(20261223)
# field g_i = -c sum_j exp(-a|d|^2) d, d=x_i-x_j MIC, a=4pi^2 b, c=pi/(6N) (scale cancels in ratios)
def compute(x,b,u=None):
    N=len(x); a=4*np.pi**2*b
    d=x[:,None,:]-x[None,:,:]; d-=np.round(d)
    np.fill_diagonal(d[:,:,0],0); np.fill_diagonal(d[:,:,1],0)
    r2=(d**2).sum(-1); w=np.exp(-a*r2); np.fill_diagonal(w,0)
    g=-(w[:,:,None]*d).sum(1)
    if u is None: u=g
    # K_ij = -w*(I-2a d d^T)
    K=-w[:,:,None,None]*(np.eye(2)[None,None]-2*a*d[:,:,:,None]*d[:,:,None,:])
    np.einsum('iikl->ikl',K)[:]=0
    explicit=np.einsum('ijkl,il->ij',K.sum(1),u) if False else np.einsum('ikl,il->ik',K.sum(1),u)
    endpoint=-np.einsum('ijkl,jl->ik',K,u)
    return g,explicit,endpoint

for N in (2,26,74):
  for b in (0.5,1,2,4):
    for kind in ('uniform','clustered'):
        ratios=[]; nr=[]; tot=[]
        for t in range(300):
            x=rng.random((N,2))
            if kind=='clustered': x=(x*0.5+rng.random(2))%1
            g,E,P=compute(x,b)
            den=(g*E).sum()
            if abs(den)>1e-12:
                ratios.append((g*P).sum()/den); nr.append(np.linalg.norm(P)/max(np.linalg.norm(E),1e-12)); tot.append((g*(E+P)).sum()/den)
        ratios=np.array(ratios)
        print(f"N={N} b={b} {kind}: proj ratio endpoint/explicit mean {ratios.mean():.3f} +- {ratios.std()/np.sqrt(len(ratios)):.3f} median {np.median(ratios):.3f} normratio {np.median(nr):.3f} total/explicit {np.median(tot):.3f}")
# smooth Fourier mode u and uniform mode checks
for mode in ('uniform','fourier1','random'):
    rs=[]
    for t in range(300):
        x=rng.random((26,2))
        if mode=='uniform': u=np.tile([1.,0.],(26,1))
        elif mode=='fourier1': u=np.stack([np.cos(2*np.pi*x[:,0]),np.sin(2*np.pi*x[:,0])],1)
        else: u=rng.normal(size=(26,2))
        g,E,P=compute(x,1,u)
        rs.append((u*P).sum()/(u*E).sum())
    print(mode, np.mean(rs), np.median(rs))

print("AGGREGATE ratio of sums")
for N in (26,74):
 for b in (0.5,1,2,4):
  for kind in ('uniform','clustered'):
    num=den=nn=dd=0
    for t in range(500):
        x=rng.random((N,2))
        if kind=='clustered': x=(x*0.5+rng.random(2))%1
        g,E,P=compute(x,b); num+=(g*P).sum(); den+=(g*E).sum(); nn+=(P*P).sum(); dd+=(E*E).sum()
    print(N,b,kind,f"proj {num/den:.3f} norm {np.sqrt(nn/dd):.3f}")
