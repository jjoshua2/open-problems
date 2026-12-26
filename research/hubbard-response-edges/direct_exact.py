"""Exhaustive reversible-kernel and filtered energy controls on two small Hubbard rings."""
from itertools import combinations,product
import numpy as np

def masks(L,n):
    return [sum(1<<i for i in r) for r in combinations(range(L),n)]

def test(L,n,w):
    states=list(product(masks(L,n),repeat=2))
    N=len(states);ids={s:i for i,s in enumerate(states)}
    H=np.zeros((N,N))
    Q=np.zeros_like(H)
    # Symmetric proposal. Missing mass is the probability of impossible hops/swaps.
    for a,state in enumerate(states):
        H[a,a]=8*(state[0]&state[1]).bit_count()
        for i,step in product(range(L),[-1,1]):
            j=(i+step)%L
            mask=(1<<i)|(1<<j)
            if {x&mask for x in state}=={1<<i,1<<j}:
                Q[a,ids[tuple(x^mask for x in state)]]+=.30/(2*L)
            for t,bits in enumerate(state):
                if bits&mask != 1<<i:continue
                r=list(state);r[t]^=mask
                b=ids[tuple(r)]
                lo,hi=sorted((i,j))
                between=((1<<hi)-(1<<(lo+1)))&bits
                H[a,b]=-(-1)**between.bit_count()
                Q[a,b]+=.70/(4*n)
    assert np.all(H==H.T) and np.allclose(Q,Q.T) and Q.sum(1).max()<=1+1e-14
    g=np.random.default_rng(3179+L)
    base=g.uniform(.3,1.7,N)*g.choice([-1,1],size=N)
    response=g.uniform(.4,1.6,N)*g.choice([-1,1],size=N)
    def reject(P):
        assert P.sum(1).max()<=1+1e-13 and P.min()>=-1e-13
        return P+np.diag(1-P.sum(1))
    def mh(v):
        return np.minimum(1,v[None,:]/v[:,None])
    K=np.linalg.matrix_power(reject(Q*mh(base**2)*mh(response**2)),2*L)
    psi=base*response
    C=[];kernels=[]
    for b in range(len(w)):
        perm=[];sign=[]
        for st in states:
            def rotate(x):
                return ((x<<b)|(x>>(L-b)))&((1<<L)-1)
            perm.append(ids[tuple(map(rotate,st))])
            tail=[(x>>(L-b)).bit_count() for x in st]
            sign.append((-1)**sum(m*(n-m) for m in tail))
        S=np.array(sign)
        assert np.array_equal(H,H[np.ix_(perm,perm)]*np.outer(S,S))
        C.append(S*psi[perm])
        kernels.append(K[np.ix_(perm,perm)])
    C=np.array(C).T
    A=C@w
    M=C**2@w
    assert min(abs(A))>1.e-10
    R=A**2/(M*w.sum())
    p=C**2*w/M[:,None]
    mix=np.einsum('ai,iab->ab',p,kernels)
    P=reject(mix*mh(R))
    target=A**2/(A@A)
    def db(d,K):
        z=d[:,None]*K
        return abs(z-z.T).max()
    E=(H@A)/A/L
    val=lambda v:v@H@v/(v@v)/L
    F=1-.06*np.tanh((E-val(A))*L/1.5)
    # Every allowed hop contributes here. In sampling, draw just one and multiply by degree.
    x=A[:,None];y=A[None,:]
    cost=(-H/L*x*y/(x*x+y*y)*(F[:,None]-F[None,:])**2).sum(1)
    estimate=target@(E*F**2+cost)/(target@F**2)
    errors=[db(M/M.sum(),mix),db(target,P),abs(target@P-target).max(),
            abs(P.sum(1)-1).max(),abs(target@E-val(A)),abs(estimate-val(A*F))]
    wrong=max(abs(target@mix-target))
    assert max(errors)<1.e-12 and wrong>1.e-5
    print(L,n,N,'mixture DB, target DB, stationarity, row, E, filtered E',
          ' '.join('%.3g'%x for x in errors),'uncorrected stationarity error %.5g'%wrong)

    return H,C,mix

if __name__=='__main__':
    test(4,2,np.ones(4))
    test(8,1,np.array([1.,np.sqrt(2.),1.]))
