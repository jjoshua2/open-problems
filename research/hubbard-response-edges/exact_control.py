"""Enumerate a periodic ring, including all signed translations and every directed hop."""
import numpy as np
from joint import STATES
from edge_control import controls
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
        raw,rb,z=controls(o[x,None],o[y,None],np.arange(len(y))[:,None],meta,
               U*m.d[x,None]/8,U*m.d[y,None]/8,8,shifts,.12,1.5,center)
        r=mass@raw[:,0]; u=mass@rb[:,0]; q=mass@z[:,0]
        assert max(abs(r-u))<1.e-11 and max(abs(q))<1.e-11
        assert abs(u[0]/u[1]-E)<1.e-11
        res.append(dict(n=n,U=U,state=name,direct=E,estimate=u[0]/u[1],error=u[0]/u[1]-E,
                    swap_error=max(abs(r-u)),max_control=max(abs(q))))
    return res

if __name__=='__main__':
    rows=[v for n in (1,2,3) for U in (4,8,12) for v in check(n,U)]
    for k in ['error','swap_error','max_control']:
        print(len(rows),k,max(abs(r[k]) for r in rows))
    save('exact_control.csv',rows)
