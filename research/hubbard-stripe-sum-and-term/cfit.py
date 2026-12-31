"""Held-out energies of: refit, refit + H term, for one position, three (1, sqrt 2, 1) and all six: cfit.py samples.npz ..."""
import sys, numpy as np
zs=[np.load(f) for f in sys.argv[1:]]; a=np.concatenate([z['a'] for z in zs]).astype(float); b=np.concatenate([z['b'] for z in zs]).astype(float); ch=np.concatenate([z['ch'] for z in zs]); z=zs[0]; L=int(z['L']); lab=z['lab']; n,T,K=a.shape; Ep=float(z['Ep'])
nr=K-2; C=z['C']; cr=np.array([C[lab==k].mean() if (lab==k).any() else 0. for k in range(nr)]); ref=np.r_[cr,float(z['c0']),0.]          # present state in reduced numbers
print('check of the reduced state', abs((a@ref)[:, :]**2).sum(1).mean(), 'samples', n, flush=True)
import os; TR=os.environ.get('TR','1')=='1'; FO=16; u=np.unique(ch); fold=np.searchsorted(u,ch)%FO
def rows(w):                                                     # w: weights over positions; every position as the centre, all from the same sample
    return np.stack([sum(w[s]*a[:,(r+s)%T] for s in range(T) if w[s]) for r in range(T)],1), np.stack([sum(w[s]*b[:,(r+s)%T] for s in range(T) if w[s]) for r in range(T)],1)
def moments(A,B):                                                # per fold: A^T A, A^T B
    g=lambda q:(A[q].reshape(-1,K).T@A[q].reshape(-1,K), A[q].reshape(-1,K).T@B[q].reshape(-1,K)); return [g(fold==j) for j in range(FO)]
def solve(S,h,use,rd):
    h=h.copy(); h[:-1,-1]=h[-1,:-1]                     # <g|H|E0 term> from H on g, which has no noise from the chosen hops
    N=ref@S@ref; mu=S@ref/N; E=ref@h@ref/N; P=np.eye(K)-np.outer(ref,mu)                  # columns with the present state taken out
    Sp=P.T@S@P/N; hp=P.T@h@P/N; g=P.T@(h@ref-E*S@ref)/N; sd=np.sqrt(np.maximum(np.diag(Sp),1e-30)); m=np.zeros(K,bool); m[:nr]=True; m[K-1]=use; m&=sd>1e-4; w=np.where(np.arange(K)<nr,rd,1e-3)[m]
    s=sd[m]; H=(hp-E*Sp)[np.ix_(m,m)]/s/s[:,None]; c=np.zeros(K); c[m]=-np.linalg.solve(H+np.diag(w),g[m]/s)/s; return P@c+ref
def cv(m,use,rd):
    S=sum(x[0] for x in m); h=sum(x[1] for x in m); num=[];den=[]
    for j in range(FO):
        c=ref if rd is None else solve(S-m[j][0],h-m[j][1],use,rd); s=c@m[j][0]@c; q=c@m[j][1]@c; k=1/(c@S@c); num.append(q*k); den.append(s*k)
    return np.array(num),np.array(den)
base=None; W={'one':[1,0,0,0,0,0],'three':[1,2**.5,1,0,0,0],'six':[1]*6}; J=lambda t:np.array([(t[0].sum()-t[0][j])/(t[1].sum()-t[1][j]) for j in range(FO)])/L
for nm,w in W.items():
    A,B=rows(w); m=moments(A,B)
    if TR:
        for S_,h_ in m: h_[:-1,-1]=h_[-1,:-1]
    for use,rds in ((None,(None,)),(False,(10,100)),(True,(10,100,1e3,1e6))):
        for rd in rds:
            t=cv(m,use,rd); base=t if base is None else base; e=t[0].sum()/t[1].sum()/L; d=J(t)-J(base); er=((FO-1)*d.var())**.5; j=J(t); print('%-6s %-14s ridge %-5s E %.6f(%.6f)  against the present state %+.6f(%.6f)'%(nm,'as it is' if use is None else 'with H term' if use else 'refit',rd,e,((FO-1)*j.var())**.5,e-base[0].sum()/base[1].sum()/L,er),flush=True)
if os.environ.get('SAVE'):                                       # SAVE=out.npz,positions,ridge
    import sys; sys.path[:0]=['.']; import ppf; o,nm,rd=os.environ['SAVE'].split(','); m=moments(*rows(W[nm]))
    if TR:
        for S_,h_ in m: h_[:-1,-1]=h_[-1,:-1]
    c=solve(sum(x[0] for x in m),sum(x[1] for x in m),True,float(rd)); st,d=ppf.load('r12x12_126_U8.npz'); print('c0',c[nr],'ce',c[-1],'largest',abs(c[:nr]).max()); st.save(o,coef=np.where(lab>=0,c[np.maximum(lab,0)],0.),c0=c[nr]-c[-1]*Ep,ce=c[-1],Ep=Ep,x=z['x'],it=0)
