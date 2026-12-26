"""Measure the components removed by a three-term cancellation and a four-term subgroup."""
from analyze import vectors,save
from joint import contrast
from windows import source
import numpy as np

def run(ly):
    rows=[]
    for s in [701,(735,791),933]:
        label='reused' if isinstance(s,tuple) else str(s)
        o=source(ly,s)
        a,_=vectors(o)
        h=a*o[...,2]
        v=np.fft.rfft(a,axis=-1)
        b=np.fft.rfft(h,axis=-1)
        d=np.array([1,2,2,2,1])/8
        n=(v.conj()*b).real*d
        w=abs(v)**2*d
        base=np.stack([n.sum(-1),w.sum(-1)],-1)
        np.testing.assert_allclose(base[...,0],(a*h).sum(-1),atol=1.e-12)
        np.testing.assert_allclose(base[...,1],1.,atol=1.e-12)
        for i in range(5):
            sector=np.stack([n[...,i],w[...,i]],-1)
            e,se,_=contrast((-1,base),(1,sector))
            rows.append(dict(ly=ly,seed=label,k=i,mass=w[...,i].mean(),delta=e,se=se))
            if s==933:print(ly,i,round(w[...,i].mean(),5),round(e*1e6),round(se*1e6))
    return rows
if __name__=='__main__':save('modes.csv',run(16)+run(32))
