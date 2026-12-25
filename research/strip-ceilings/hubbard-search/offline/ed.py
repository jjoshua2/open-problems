"""exact diagonalisation of small Hubbard clusters, to test hub.py"""
import numpy as np, itertools, scipy.sparse as sp, scipy.sparse.linalg as sla
def ed(n,hop,U,nu,nd,mu=None):
    from math import comb
    st=lambda k:[sum(1<<i for i in c) for c in itertools.combinations(range(n),k)]
    A,B=st(nu),st(nd); ia={s:i for i,s in enumerate(A)}; ib={s:i for i,s in enumerate(B)}
    def kin(S,ix):
        r=[];c=[];v=[]
        for x in S:
            for (i,j),t in hop.items():
                for a,b in ((i,j),(j,i)):
                    if x>>b&1 and not x>>a&1:
                        y=x^(1<<b)^(1<<a); lo,hi=min(a,b),max(a,b); sg=(-1)**bin((x>>(lo+1))&((1<<(hi-lo-1))-1)).count('1'); r.append(ix[y]);c.append(ix[x]);v.append(t*sg)
        return sp.csr_matrix((v,(r,c)),shape=(len(S),)*2)
    d=np.array([[sum(U for i in range(n) if a>>i&1 and b>>i&1)+(sum(mu[i]*((a>>i&1)+(b>>i&1)) for i in range(n)) if mu is not None else 0) for b in B] for a in A],float).ravel()
    H=sp.kron(kin(A,ia),sp.eye(len(B)))+sp.kron(sp.eye(len(A)),kin(B,ib))+sp.diags(d)
    return H
def ground(*a,**k):
    H=ed(*a,**k); return sla.eigsh(H.tocsr(),k=1,which='SA')[0][0] if H.shape[0]>20 else np.linalg.eigvalsh(H.toarray())[0]
