"""Independent FP64 ratios for the original and mixed first-order samplers."""
from pathlib import Path
import json
import numpy as np
from geometry import instance,matrix
from qrec_verify.hamiltonians import spin_lattice,spin_model
from qrec_verify.instance import per_site_divisor

def psi(z,K,x):
    t,m,q,p=z['oldtw']
    assert p==2 and np.allclose(z['f'],z['f'].T,rtol=0,atol=1e-9)
    f=z['f']
    up=np.flatnonzero(x>0)
    dn=np.flatnonzero(x<0)
    A=f[np.ix_(up,dn)]
    sign,log=np.linalg.slogdet(A)
    B=np.linalg.inv(A)
    C=f[np.ix_(up,up)]
    X=f[np.ix_(dn,dn)]@B
    P=X*(B@C)+B*(A.T-X@C)
    h=-.5*K[np.ix_(dn,up)]*P
    u=.125*(x@K@x)+h.sum()-m
    a=1/(1+((h*h).sum()/q)**2)
    g=1-t*(1-a)*u
    return sign*(-1 if up.sum()%2 else 1)*np.sign(g), log-t*a*u+np.log(abs(g))

def check(path):
    state=path.stem.split('-',1)[1].rsplit('-',1)[0]
    z=dict(np.load('extend/'+state+'.npz'))
    name=str(z['name'])
    K=matrix(name)
    inst=json.loads(Path('instances',instance(name)+'.json').read_text())
    l=spin_lattice(inst)
    _,H,_=spin_model(**{k:l[k] for k in ('n','nn','nnn','J1','J2')})
    raw=np.load(path)
    np.testing.assert_array_equal(raw['tw'],z['oldtw'])
    n=len(K)
    xs=raw['xs'].reshape(-1,n)
    q=raw['o'].reshape(-1,4)
    idx=np.unique([0,len(xs)//2,len(xs)-1,q[:,3].argmin(),q[:,3].argmax(),q[:,1].argmax()])
    err=[]
    for i in idx:
        x=xs[i]
        s,v=psi(z,K,x)
        y,w=H.get_conn(x)
        terms=np.array([a*s*np.exp(b-v) for a,b in (psi(z,K,t) for t in y)])
        el=w@terms/per_site_divisor(inst)
        err.append(float(abs(el-q[i,3]/n)))
    return dict(n=len(idx),ids=idx.tolist(),max_per_site=max(err),errors=err)

if __name__=='__main__':
    import sys
    files=sys.argv[1:] or sorted([*Path('out').glob('linear-*.npz'),*Path('out').glob('mixed1-*.npz')])
    result={}
    for path in files:
        path=Path(path)
        r=check(path)
        result[path.stem]=r
        print(path,r['max_per_site'],flush=True)
    Path('extend/control_checks.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    assert all(r['max_per_site']<1e-6 for r in result.values())
