import numpy as np, itertools
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from sectors import build
# two-site RDM in occupation basis of sites (i,j)
def rdm2(states,v,L,i,j):
    # encode site as 0..3
    groups={}
    for n,s in enumerate(states):
        oi=((s[0]>>i)&1)+2*((s[1]>>i)&1)
        oj=((s[0]>>j)&1)+2*((s[1]>>j)&1)
        # environment key
        mu=s[0] & ~((1<<i)|(1<<j))
        md=s[1] & ~((1<<i)|(1<<j))
        groups.setdefault((mu,md),{})[(oi,oj)]=v[n]
    R=np.zeros((16,16))
    for env,d in groups.items():
        keys=list(d)
        for a in keys:
            for b in keys:
                R[a[0]*4+a[1], b[0]*4+b[1]] += d[a]*d[b]
    return R
lab={0:'.',1:'u',2:'d',3:'X'}
states2=[(a,b) for a in range(4) for b in range(4)]
# local ops
Hp=np.zeros((16,16))
for s in states2:
    for bit in (1,2):
        for a,b in ((0,1),(1,0)):
            A=s[a];B=s[b]
            if (A&bit) and not (B&bit):
                t=list(s); t[a]=A^bit; t[b]=B|bit; t=tuple(t)
                Dc=lambda x: sum(1 for o in x if o==3)
                if Dc(s)==Dc(t):
                    Hp[states2.index(t),states2.index(s)] += -1
delta=np.array([(s[0] not in (1,2))+(s[1] not in (1,2)) for s in states2],float)
for L,bc,U in [(6,'P',2.5),(10,'P',2),(8,'O',1.75)]:
    states,Dv,K,Kp=build(L,bc)
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    e,v=eigsh(H,k=1,which='SA',tol=1e-12); v=v[:,0]
    i,j=(0,1)
    R=rdm2(states,v,L,i,j)
    print(bc,L,U,'trace',R.trace(),'kpres',np.trace(R@Hp),'delta',np.trace(R@diags(delta)) if False else np.sum(np.diag(R)*delta))
    ev,W=np.linalg.eigh(Hp+np.diag(delta))
    # occupation of local eigenmodes
    occ=np.diag(W.T@R@W)
    for k in np.argsort(occ)[::-1][:6]:
        vec=W[:,k]
        desc=', '.join(f'{lab[states2[q][0]]}{lab[states2[q][1]]}:{vec[q]:.2f}' for q in range(16) if abs(vec[q])>0.15)
        print('   mode',k,'local eig',round(ev[k],3),'occ',round(occ[k],4),desc)
    # occupations of configurations
    print('   config probs', {lab[a]+lab[b]:round(R[q,q],4) for q,(a,b) in enumerate(states2)})
