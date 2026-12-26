"""Descriptive scale calibrations. Each fold holds out every sample at one lattice size."""
from analyze import save
from block_check import read
import numpy as np

def scale():
    r=read('block_errors.csv')
    shape=np.array([t['graph'].split('_')[0] for t in r])
    def field(k):return np.array([float(t[k]) for t in r])
    rows=[]
    for n in [2,3]:
        key='all'+str(n)
        y=field(key)
        v=field(key+'_res')**2/field('N')
        # Subtracting two published errors cancels the exact reference.
        z=np.maximum(0.,field('all'+str(n-1))-y)
        x=v/(4+field('U'))
        tests={'variance':v,'variance_over_U':v/field('U'),'shifted':x,'last_drop':z,'geometric':np.sqrt(x*z)}
        for name,u in tests.items():
            p=np.zeros_like(y)
            for hold in sorted(set(shape)):
                valid=(shape!=hold)&(u>1.e-16)&(y>1.e-12)
                c=np.median(y[valid]/u[valid])
                p[shape==hold]=c*u[shape==hold]
            ok=abs(np.log2(np.maximum(y,1.e-10)/np.maximum(p,1.e-10)))<=1
            rows.append(dict(depth=n,proxy=name,within_two=int(ok.sum()),cases=len(y),
                             mae=abs(y-p).mean(),largest=abs(y-p).max()))
    save('block_scale.csv',rows)
if __name__=='__main__':scale()
