"""Softest singlet and triplet patterns of a large projected pair state, momentum by momentum.
Pattern chosen on half of the chains, cost measured on the other half (so the minimum is not biased low by noise)."""
import sys, itertools, numpy as np, scipy.linalg as sl, vmc_soft as V
def blocks(N,bi,bj,ext,nbasis):
    """translation-orbit coordinates of bonds and sites for cells in lexicographic order, basis inner"""
    ext=tuple(ext); cells=list(itertools.product(*map(range,ext))); ix={c:k for k,c in enumerate(cells)}; Nc=len(cells)
    look={}; 
    for b,(i,j) in enumerate(zip(bi,bj)): look.setdefault(tuple(sorted((int(i),int(j)))),[]).append(b)
    typ=-np.ones(len(bi),int); cell=np.zeros(len(bi),int); nt=0; used=set()
    for b in range(len(bi)):
        if typ[b]>=0: continue
        for k,c in enumerate(cells):
            s=lambda i:ix[tuple((np.array(cells[i//nbasis])+c)%ext)]*nbasis+i%nbasis
            t=[u for u in look[tuple(sorted((s(int(bi[b])),s(int(bj[b])))))] if u not in used][0]; used.add(t); typ[t]=nt; cell[t]=k
        nt+=1
    C=np.array(cells); ks=[np.array(k) for k in itertools.product(*map(range,ext))]
    ph=np.exp(-2j*np.pi*(np.array([[(c*k/np.array(ext)).sum() for c in C] for k in ks]))) # k x cell
    def P(kk,which):
        if which=='S': M=np.zeros((nt,len(bi)),complex); M[typ,np.arange(len(bi))]=ph[kk][cell]
        else: M=np.zeros((nbasis,N),complex); M[np.arange(N)%nbasis,np.arange(N)]=ph[kk][np.arange(N)//nbasis]
        return M/np.sqrt(Nc)
    return ks,P,nt
def minimum(A0,A1,B0,B1,cut):
    """pattern from A, cost from B"""
    s,U=np.linalg.eigh(A0); k=s>cut*s.max(); X=U[:,k]/np.sqrt(s[k]); w,Y=np.linalg.eigh(X.conj().T@A1@X); v=X@Y[:,0]
    return (v.conj()@B1@v).real/(v.conj()@B0@v).real, v, w[0]
def scan(G0,G1,nb,ks,P,cut=1e-3,ng=8):
    """G0,G1 per chain -> table of (channel,k,omega,se)"""
    n=len(G0); g=np.array_split(np.arange(n),ng); out=[]
    ch=lambda idx:V.channels(G0[idx].mean(0),G1[idx].mean(0),nb)
    full=ch(np.arange(n)); tr=[ch(np.concatenate([g[j] for j in range(ng) if j!=i])) for i in range(ng)]; te=[ch(g[i]) for i in range(ng)]
    for name,a,b in (('S',2,3),('T',4,5)):
        for kk,k in enumerate(ks):
            if name=='T' and not k.any() and len(P(kk,name))==1: continue
            p=P(kk,name); q=p.conj().T; pr=lambda M:p@M@q; num=[];den=[]
            for i in range(ng):
                A0,A1=pr(tr[i][a]),pr(tr[i][b])
                if name=='T' and not k.any(): z=np.ones(len(A0))/np.sqrt(len(A0)); Q=np.eye(len(A0))-np.outer(z,z); A0=Q@A0@Q; A1=Q@A1@Q
                _,v,_=minimum(A0,A1,A0,A1,cut); num.append((v.conj()@pr(te[i][b])@v).real); den.append((v.conj()@pr(te[i][a])@v).real)
            num,den=np.array(num),np.array(den); w=num.sum()/den.sum(); jk=np.array([(num.sum()-num[i])/(den.sum()-den[i]) for i in range(ng)]); se=np.sqrt((ng-1)/ng*((jk-jk.mean())**2).sum())
            A0,A1=pr(full[a]),pr(full[b]); 
            if name=='T' and not k.any(): A0=Q@A0@Q; A1=Q@A1@Q
            _,v,wm=minimum(A0,A1,A0,A1,cut); out.append((name,tuple(int(t) for t in k),w,se,wm,v/np.abs(v).max(),float(np.linalg.eigvalsh(A0)[-1])))
    return full,out
