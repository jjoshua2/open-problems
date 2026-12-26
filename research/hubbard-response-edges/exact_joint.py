"""Enumerate a periodic ring, including all signed translations and every directed hop."""
import numpy as np
from joint import kernel,local,STATES
from analyze import save
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'hubbard-shell-sectors'))
from models import Model,Graph

def check(n,U):
    m=Model(Graph(8,1,'PO',n))
    H=m.H(U)
    # A stripe-like breaking of translation plus random support, unequal across orbits.
    s,_=m.slater()
    state=(s+.2*np.random.default_rng(342+n).standard_normal(len(s))/np.sqrt(len(s)))*np.exp(-1.1*m.d)
    state/=np.linalg.norm(state)
    def translate(z,b):
        q=m.occ+b
        swaps=np.sum(q>=8,axis=1)
        phase=1.-2.*((swaps*(n-swaps))%2)
        addr={int(t):i for i,t in enumerate(m.bits)}
        p=[addr[int(t)] for t in np.sum(1<<(q%8),axis=1)]
        return ((phase[:,None]*phase[None,:])*z.reshape((len(p),)*2)[np.ix_(p,p)]).ravel()
    a=np.stack([translate(state,b) for b in range(8)],axis=-1)
    h=H@a
    for b in range(8):np.testing.assert_allclose(h[:,b],translate(H@state,b),atol=1.e-13)
    o=np.stack([np.log(abs(a)),np.sign(a),h/a/8],axis=-1)
    deg=np.diff(m.T.indptr)
    x=np.repeat(np.arange(len(a)),deg)
    y=m.T.indices
    meta=np.zeros((len(y),1,6))
    meta[:,0,0]=deg[x];meta[:,0,1]=-m.T.data;meta[:,0,5]=deg[y]
    mass=(a*a).sum(-1)[x]/(8*deg[x])
    assert abs(mass.sum()-1)<1.e-12
    res=[]
    for name,shifts in {**STATES,'root2':{0:1,1:2**.5,2:1}}.items():
        t=np.zeros(8)
        for i in shifts:t[i]=shifts[i] if isinstance(shifts,dict) else 1.
        u=a@t
        hu=H@u
        ref=(hu@u)/(u@u)/8
        # Fixed nonzero offset from the exact parent to exercise arbitrary centers.
        center=ref+.07
        v=u*(1-.12*np.tanh((hu/u-8*center)/1.5))
        E=v@(H@v)/(v@v)/8
        var=[]
        for mode in ('individual','mixture','degree'):
            k=kernel(o[x,None],o[y,None],np.arange(len(y))[:,None],meta,8/6,shifts,mode)
            r=local(k,8/6,.12,center=center)[:,0]
            num,den,ab,edge=mass@r
            check=num/den
            assert abs(check-E)<1.e-11 and (num+ab-edge)/den>=E-1.e-12
            var.append(mass@((r[:,3]-edge)**2))
            res.append(dict(n=n,U=U,dim=len(a),directed=len(x),state=name,estimator=mode,
                      direct=E,estimated=check,err=check-E,edge_variance=var[-1]/den**2))
        assert var[-1]<=min(var[:-1])+1.e-14
    return res

if __name__=='__main__':
    rows=[v for n in (1,2,3) for U in (4,8,12) for v in check(n,U)]
    print('Comparisons',len(rows),'max abs diff',max(abs(r['err']) for r in rows))
    save('exact_joint.csv',rows)
