"""Independent NumPy replay of the fresh projected steps and their paired uncertainties."""
import numpy as np
from hashlib import sha256
from pathlib import Path
import csv,sys

def table(p):
    with open(p) as f:return list(csv.DictReader(f))

def check(n):
    if not __debug__:raise RuntimeError('assertions required')
    root=f'newenv{n}'
    hashes=Path(f'{root}-archive.sha256').read_text().splitlines()
    assert len(hashes)==4
    data=[]
    for i,line in enumerate(hashes):
        h,p=line.split()
        assert p==f'{root}_part{i}.npz' and sha256(Path(p).read_bytes()).hexdigest()==h
        with np.load(p) as a:
            assert int(a['seed'])=={16:84061,32:84067}[n]
            data.append([a[k] for k in ('x','y','m','rows')])
    X,Y,m,r=[np.concatenate(d) for d in zip(*data)]
    j=(r,np.arange(40))
    w=np.ones(8) if n==16 else np.array([1.,2.**.5,1.])
    ref={16:-.760047,32:-.758635}[n]
    inc=[a for a in table('step_coeff.csv') if a['fit']=='mixed']
    knots=[0]+[float(a['hi']) for a in inc]
    val=np.cumsum([0]+[float(a['increment']) for a in inc])
    def unscaled(o):
        pivot=o[...,0].max(-1)
        v=np.exp(o[...,0]-pivot[...,None])*o[...,1]
        d=(v*v).sum(-1)+v.sum(-1)**2/3
        return v,pivot,d
    a,p,D=unscaled(X)
    b,q,F=unscaled(Y)
    # Relative unnormalized endpoint scales, retaining the entire translation sum.
    u=np.exp(q-p[j])
    factor=4*m[...,0]*m[...,1]*u/(D[j]+F*u*u)/(6*n)
    def window(v,e,i):
        idx=(i+np.arange(len(w)))%8
        rho=v[...,idx]*w
        t=rho*e[...,idx]
        return rho,t,rho.sum(-1),t.sum(-1)
    def trial(v,A,HA,rule):
        if rule=='raw':return np.zeros_like(A)
        s=abs(A) if rule=='mixed' else .5*(abs(A)+abs(v).sum(-1))
        z=np.divide(HA-ref*A,s,out=np.zeros_like(A),where=s>0)
        step=-np.sign(z)*s*np.interp(abs(z)*np.sqrt(576*n),knots,val)
        if rule=='restored':return np.sign(A)*abs(A+step)-A
        return step
    def contribution(rule,lam):
        ans=np.zeros((2,80,40))
        for i in range(8):
            v,t,A,H=window(a,X[...,2],i)
            y,h,B,K=window(b,Y[...,2],i)
            d=trial(v,A,H,rule);f=trial(y,B,K,rule)
            s=lam**2
            left=d*d/(A*A+s*(v*v).sum(-1))
            right=f*f/(B*B+s*(y*y).sum(-1))
            # Expanded coefficient form with raw amplitudes and per-draw bridge division.
            ans[1]+=(A+d)**2/D
            ans[0]+=((A+2*d+A*left)*H+s*left*(v*t).sum(-1))/D
            cross=(left[j]+right)*(A[j]*B+s*(v[j]*y).sum(-1))
            np.add.at(ans[0],j,factor*(cross-2*d[j]*f))
        return ans
    def ratios(z):
        # Recompute samples retained after each deletion directly.
        def E(t):return t[0].sum()/t[1].sum()
        return np.array([E(z)]+[E(np.delete(z,i,axis=2)) for i in range(40)])
    def se(t):return np.linalg.norm(t[1:]-t[1:].mean())*np.sqrt(39/40)
    single=np.stack([((a*a)*X[...,2]).sum(-1)/D,(a*a).sum(-1)/D])
    pr=ratios(contribution('raw',.5) if n==16 else single)
    actual=table(f'{root}_test.csv')
    errors=[]
    for lam in (.5,.1,1.):
        y={k:ratios(contribution(k,lam)) for k in ('raw','mixed','half','restored')}
        for k,z in y.items():
            row,=[a for a in actual if a['rule']==k and float(a['aux'])==lam]
            results=dict(candidate=z[0],candidate_se=se(z),pr_mean=pr[0],pr_se=se(pr))
            for name,t in [('delta',y['raw']),('vs_mixed',y['mixed']),('vs_restored',y['restored']),('vs_pr',pr)]:
                results[name]=(z-t)[0];results[name+'_se']=se(z-t)
            errors.extend(abs(v-float(row[name])) for name,v in results.items())
    print(n,'40 chains, four hashes, checked values',len(errors),'max absolute discrepancy',max(errors))
    assert len(errors)==144 and max(errors)<1.e-11
if __name__=='__main__':
    for n in (map(int,sys.argv[1:]) if sys.argv[1:] else [16,32]):check(n)
