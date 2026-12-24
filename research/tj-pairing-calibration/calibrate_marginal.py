"""Small t-J pairing calibration, deterministic sparse exact diagonalization.
16 sites, zero double occupancy, t=1, J(S.S-nn/4), minimal |Sz|.
No claim of thermodynamic superconductivity or new QMBL record.
"""
import numpy as np
from itertools import combinations
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh, LinearOperator
from fractions import Fraction
import json,time,os

N=16
def mask(x): return sum(1<<i for i in x)

def basis(h):
    ne=N-h
    states=[]
    for holes in combinations(range(N),h):
        occ=[i for i in range(N) if i not in holes]; om=mask(occ)
        states.extend((u | ((om^u)<<N)) for u in (mask(up) for up in combinations(occ,(ne+1)//2)))
    return np.sort(np.array(states,dtype=np.uint32))

def build(h,periodic):
    b=basis(h); U=b&65535; D=b>>16; O=U|D
    edges={tuple(sorted((x*4+y,(x+i)%4*4+(y+j)%4))) for x in range(4) for y in range(4)
           for i,j in [(1,0),(0,1)] if periodic or (x+i<4 and y+j<4)}
    assert len(edges)==(32 if periodic else 24)
    hr=[];hc=[];hd=[];jr=[];jc=[];jd=[]
    diag=np.zeros(len(b),dtype=np.int8)
    def locate(bp):
        ix=np.searchsorted(b,bp)
        assert np.array_equal(b[ix],bp)
        return ix
    for i,j in sorted(edges):
        m=(1<<i)|(1<<j)
        # Fock site-major sign: number of occupied sites strictly between i,j.
        between=((1<<j)-1)^((1<<(i+1))-1)
        for shift,spin in [(0,U),(16,D)]:
            active=(((spin>>i)&1)>0)&(((O>>j)&1)==0) | ((((spin>>j)&1)>0)&(((O>>i)&1)==0))
            k=np.flatnonzero(active)
            hr.append(locate(b[k]^(np.uint32(m)<<np.uint32(shift))));hc.append(k)
            par=np.bitwise_count(O[k]&between)%2
            hd.append((2*par.astype(np.int8)-1))
        opp=(((U>>i)&1)>0)&(((D>>j)&1)>0) | ((((D>>i)&1)>0)&(((U>>j)&1)>0))
        k=np.flatnonzero(opp)
        diag[k]-=1
        jr.append(locate(b[k]^np.uint32(m|(m<<16))));jc.append(k);jd.append(np.ones(len(k),dtype=np.int8))
    jr.append(np.arange(len(b)));jc.append(np.arange(len(b)));jd.append(diag)
    T=coo_matrix((np.concatenate(hd),(np.concatenate(hr),np.concatenate(hc))),shape=(len(b),)*2).tocsr() if hr else coo_matrix((len(b),)*2,dtype=np.int8).tocsr()
    X=coo_matrix((np.concatenate(jd),(np.concatenate(jr),np.concatenate(jc))),shape=(len(b),)*2).tocsr()
    assert (T-T.T).nnz==0 and (X-X.T).nnz==0
    Hholes=(~O)&65535
    adj=np.zeros(len(b),dtype=bool)
    if h==2:
        for i,j in edges: adj |= (Hholes==((1<<i)|(1<<j)))
    return b,T,X,adj,len(edges)

def run(periodic,h):
    b,T,X,adj,nb=build(h,periodic)
    rng=np.random.default_rng(100+h+int(os.environ.get("SEED_OFFSET","0")))
    v0=rng.standard_normal(len(b)); data={}
    for J in [0.4,0.2,0.6]:
        H=T.astype(float)+(J/2)*X
        t=time.monotonic()
        e,v=eigsh(H,k=1,v0=v0,which="SA",tol=1e-10,ncv=24); v=v[:,0]; v0=v+.01*rng.standard_normal(len(b))/len(b)**.5
        r=np.linalg.norm(H@v-e[0]*v)
        coeff=Fraction(str(J))/2
        qh=T.astype(np.int64)*coeff.denominator+X.astype(np.int64)*coeff.numerator
        w=np.rint(v/np.max(np.abs(v))*100000).astype(np.int64)
        assert len(w)*int(np.max(abs(w)))**2*int(np.max(abs(qh).sum(axis=1)))<2**63
        E=Fraction(int(w@(qh@w)),int(w@w)*coeff.denominator)
        d={"pbc":periodic,"holes":h,"J":J,"n":len(b),"E":float(e[0]),"resid":float(r),"upper":str(E),"upperE":float(E),"secs":time.monotonic()-t}
        if h==2:
            d.update(neighbor_prob=float(np.sum(v[adj]**2)),uniform_prob=nb/120,neighbor_enrich=float(np.sum(v[adj]**2))/(nb/120))
            # More appropriate null for open edges: same one-body hole marginal,
            # independent samples conditioned on distinct sites.
            hs=(~((b&65535)|(b>>16)))&65535
            pair_probs={mask((i,j)):float(np.sum(v[hs==mask((i,j))]**2)) for i,j in combinations(range(N),2)}
            marg=np.array([sum(p for hs,p in pair_probs.items() if hs&(1<<i))/2 for i in range(N)])
            edges={tuple(sorted((x*4+y,(x+i)%4*4+(y+j)%4))) for x in range(4) for y in range(4) for i,j in [(1,0),(0,1)] if periodic or (x+i<4 and y+j<4)}
            normalizer=sum(marg[i]*marg[j] for i,j in combinations(range(N),2))
            null=sum(marg[i]*marg[j] for i,j in edges)/normalizer
            d.update(marginal_null= float(null),marginal_enrich=d["neighbor_prob"]/float(null))
        print(json.dumps(d),flush=True)
        data[J]=d
    return data

if __name__=="__main__":
    ans={}
    for p in [False,True]:
        for h in [0,1,2]: ans[p,h]=run(p,h)
        for J in [.2,.4,.6]:
            a,b,c=[ans[p,h][J]["E"] for h in [0,1,2]]
            print(json.dumps({"pbc":p,"J":J,"binding":c+a-2*b}),flush=True)

