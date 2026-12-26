"""Check the fitted products, shared coefficients and all five paired screens separately."""
import json,csv
from pathlib import Path
import numpy as np
from parts_draw import source

def check(n,tag):
    params=json.loads(Path('parts_coeff.json').read_text())
    mu,sig=np.array(params['spec'][str(n)])
    _,q,r,m=source(n,tag)
    with np.load(f'parts_{tag}{n}.npz') as f:F=f['F'];c=float(f['c0'])
    log=q[...,0]
    pivot=log.max(-1,keepdims=True)
    a=np.exp(log-pivot)*q[...,1]
    density=(a*a).sum(-1)+a.sum(-1)**2/3
    v=a*q[...,3]
    h=a*q[...,2]
    j=r,np.arange(q.shape[1])
    out={k:np.zeros((80,40,4)) for k in ['raw',*params['coefs']]}
    worst=0
    for origin in range(8):
        w=np.ones(8) if n==16 else np.sqrt([1,2,1])
        idx=(np.arange(len(w))+origin)%8
        A=a[...,idx]@w
        B=v[...,idx]@w
        H=h[...,idx]@w
        f=np.einsum('...ik,...i,i->...k',F[...,idx,:],v[...,idx],w)
        worst=max(worst,np.max(abs(c*B+f.sum(-1)-A)/(1+abs(A))))
        norm=A**2/density
        u=(f-B[...,None]*mu)/(sig*A[...,None])
        z=u/np.sqrt(1+u*u)
        p=2*(A-B)/A
        b=p/(1+p*p);g=p*b
        X=np.concatenate([b[...,None],g[...,None],z,(2*b)[...,None]*z,g[...,None]*z],-1)
        assert X.shape[-1]==41 and np.isfinite(X).all()
        # Compute the individual balance as the product of signed amplitudes divided by the sum of squares.
        rel=np.exp(pivot[80:,:,0]-pivot[:80,:,0][j])*A[80:]/A[:80][j]
        edge=4*m[...,0]*m[...,1]*norm[:80][j]*rel/((1+rel**2)*6*n)
        for key,coef in dict(raw=[],**params['coefs']).items():
            step=np.einsum('...k,k->...',X[...,:len(coef)],np.array(coef))
            assert np.max(abs(step))<=.1400001
            W=norm[:80]*(1+step[:80])**2
            R=edge*(step[:80][j]-step[80:])**2
            y=out[key]
            y[...,0]+=W*H[:80]/A[:80];y[...,1]+=W
            y[...,0][j]+=R
            y[...,2][j]+=abs(R)
            y[...,3][j]+=R
    def values(y):
        def stat(t):
            a,b,c,d=t.sum(axis=(0,1))
            return np.array([a/b,(a+c-d)/b])
        return np.stack([stat(y)]+[stat(np.delete(y,i,axis=1)) for i in range(40)])
    sums={k:values(z) for k,z in out.items()}
    def se(t):return np.sqrt(39/40)*np.linalg.norm(t[1:]-np.mean(t[1:]))
    mode='fit' if tag=='bridge' else 'test'
    with open('parts_'+mode+'.csv') as f:
        rows=[v for v in csv.DictReader(f) if int(v['ly'])==n and v['group']==tag]
    assert len(rows)==4
    errs=[]
    for row in rows:
        V=sums[row['kind']];R=sums['raw']
        for name,t in [('candidate',V[:,0]),('delta',V[:,0]-R[:,0]),('unsigned_delta',V[:,1]-R[:,0]),
                       *[('vs_'+k,sums[k][:,0]-V[:,0]) for k in params['coefs']]]:
            key='unsigned_se' if name=='unsigned_delta' else name+'_se'
            errs.extend([abs(t[0]-float(row[name])),abs(se(t)-float(row[key]))])
    print(n,tag,'max projection discrepancy',worst,'values',len(errs),'worst absolute discrepancy',max(errs))
    assert worst<1.e-7 and len(errs)==56 and max(errs)<1.e-11
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    for n,t in [(16,'bridge'),(32,'bridge'),(16,'rep'),(16,'newenv'),(32,'newenv')]:check(n,t)
