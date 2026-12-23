import numpy as np
def stats(O,e,D,cols,mask):
    cols=list(cols); o=O[np.ix_(mask,cols)]; oo=o-o.mean(0); sc=oo.std(0)+1e-12; oo/=sc; ee=e[mask]
    g=2*(oo*(ee-ee.mean())[:,None]).mean(0)
    A=(oo.T@(D[np.ix_(mask,cols)]/sc))/len(oo)+2*((oo*(ee-ee.mean())[:,None]).T@oo)/len(oo)
    return g,(A+A.T)/2,sc
def fit(O,e,D,cols,mask,shift):
    g,A,sc=stats(O,e,D,cols,mask)
    lam_s=-0.5*np.linalg.solve(A+shift*np.eye(len(g)),g)
    lam=np.zeros(O.shape[1]); lam[list(cols)]=lam_s/sc; return lam
def pred(O,e,D,lam,mask,L):
    cols=np.nonzero(lam)[0]; g,A,sc=stats(O,e,D,cols,mask); ls=lam[cols]*sc
    return (g@ls+ls@A@ls)/L*1e5
