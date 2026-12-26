"""Recompute the three main bare-action contrasts without the original kernel or feature code."""
from pathlib import Path
from hashlib import sha256
import csv
import numpy as np

def csvrows(path):
    with open(path) as f:return list(csv.DictReader(f))

def moment(o,H,coef,n):
    # Work from log magnitudes, scaling each draw by its largest component.
    pivot=o[...,0].max(-1)
    v=np.exp(o[...,0]-pivot[...,None])*o[...,1]
    rho=(v*v).sum(-1)+v.sum(-1)**2/3
    e0=-.760047 if n==16 else -.758635
    w=np.ones(8) if n==16 else np.sqrt([1.,2.,1.])
    shifts=(np.arange(8)[:,None]+np.arange(len(w)))%8
    def combine(y):return (v*y)[...,shifts]@w
    s=combine(1.)
    d=2*(s-combine(o[...,3]))/s
    K=6*n*combine(H-e0*o[...,3])/s
    scale=2*np.sqrt(n/16)
    u=np.tanh((K+1.5*d)/scale)
    a,b,c,f,g,h=coef
    ratio=1+a*np.tanh(K/scale)+b*u+d*((c+g*u)+(f+h*u)*d)/(1+d*d)
    return s,pivot[...,None],rho[...,None],combine(o[...,2])/s,ratio

def energy(n,tag,coef):
    chain=0
    for i in range(4):
        with np.load(f'{tag}{n}_part{i}.npz') as a,np.load(f'bare_{tag}{n}_{i}.npz') as b:
            s,z,rho,E,f=moment(a['x'],b['x'],coef,n)
            t,y,_,_,g=moment(a['y'],b['y'],coef,n)
            m=a['m'];rows=a['rows']-20*i
            assert rows.min()>=0 and rows.max()<20
            j=rows,np.arange(40)
            amp=s**2/rho
            rel=np.exp(y-z[j])*t/s[j]
            hop=4*m[...,0,None]*m[...,1,None]/(6*n)
            q=amp[j]*hop*(f[j]-g)**2/(rel+1/rel)
            def total(v):return v.sum(axis=(0,2))
            chain=chain+np.stack([total(amp*E),total(amp),total(amp*f*f*E)+total(q),
                                    total(amp*f*f),total(abs(q))-total(q)],axis=1)
    def estimate(c):
        r,w,l,u,extra=c.T
        return np.stack([r/w,l/u,l/u-r/w,(l+extra)/u-r/w]).T
    mean=estimate(chain.sum(0))
    deleted=estimate(chain.sum(0)-chain)
    return mean,deleted.std(axis=0)*np.sqrt(39)

def audit():
    if not __debug__:raise RuntimeError('assertions required')
    files=Path('action-archive.sha256').read_text().splitlines()
    assert len(files)==16
    for line in files:
        h,file=line.split()
        assert sha256(Path(file).read_bytes()).hexdigest()==h
    print('16 file hashes matched')
    coef=[float(a['weight']) for a in csvrows('bare_coeff.csv')]
    assert len(coef)==6 and sum(map(abs,coef))<.09
    for n,tag,state in [(16,'bridge','eight'),(16,'rep','eight'),(32,'bridge','three')]:
        mean,se=energy(n,tag,coef)
        row,=[a for a in csvrows('bare_test.csv') if (int(a['ly']),a['run'],a['state'],a['rule'])==(n,tag,state,'fit')]
        truth=np.array([[float(row['unsigned_se' if k=='unsigned_delta' and s else k+s]) for k in ('host','candidate','delta','unsigned_delta')] for s in ('','_se')])
        # unsigned_se is named separately in the common table.
        err=abs(np.stack([mean,se])-truth).max()
        assert err<1.e-11
        print(n,tag,'max absolute error',err)
if __name__=='__main__':audit()
