"""Condition on low and high reciprocal charge-pair deformations after the 31-term projection."""
from scan import *
from itertools import product
pf=ct.CDLL('./spectra/pairs.so');pf.fourier.argtypes=[I,I,I,I,D,V,V,V];pf.fourier.restype=None
def kspace(n):
    k=2*np.pi/np.sqrt(n*np.pi)
    u=np.array([t for t in product(range(-20,21),repeat=2) if t>(0,0) and np.linalg.norm(t)*k<4.5])
    z=(u*u).sum(1);freq=np.searchsorted(np.unique(z),z);b=np.where(freq<16,freq,16+(np.sqrt(z)*k/.24).astype(int))
    _,h=np.unique(b,return_inverse=True);spec=np.ascontiguousarray(np.column_stack([u,h]),np.int32)
    bands=h.max()+1
    def source(x,d,n,t):
        x=np.ascontiguousarray(x,float);y=np.empty((len(x),bands,2*n+1))
        pf.fourier(n,len(x),len(spec),bands,k,spec.ctypes.data,x.ctypes.data,y.ctypes.data)
        return np.concatenate([channel(x,d,n,t),radial(x,d,n,[shapes['P25']]),y],1)
    return source,bands,[np.unique(z[h==i]).tolist() for i in range(bands)]
def main(id):
    y=bank('direct'+id)[:,::2];d,n,t=geom(y);src,m,bands=kspace(n)
    x=y[0,0,7:];u=np.random.default_rng(975).normal(size=x.shape);eps=1.e-5
    z=src(np.stack([x,x+eps*u,x-eps*u]),d,n,t)
    fd=max(abs((z[1,:,0]-z[2,:,0])/(2*eps)-z[0,:,1:]@u))
    assert fd<1.e-5
    a=feature(y,30,np.arange(32+m),src);b,G,c=moments(split(a,0));test=split(a,1)
    I=np.eye(len(c));out=dict(fd=fd,bands=bands,results={})
    def solve(idx):return choose(b,G,I[idx].T,.012)
    base=solve(np.arange(31));score0=one(test,base,c)[0]
    for name,extra in [('none',np.r_[0:0]),('low',np.r_[:8]),('high',np.r_[8:m]),('all',np.r_[:m])]:
        ix=np.r_[:31,32+extra]
        ref=solve(ix);tot=solve(np.r_[ix,31])
        fv,F=one(test,ref-base,c);pv,P=one(test,tot-ref,c);av,A=one(test,tot-base,c)
        out['results'][name]=dict(pairs=F,pade=P,both=A,extra=err(av-fv),coeff=tot-base,conditional=err(one(test,tot,c)[0]-one(test,ref,c)[0]))
    save('pair'+id,out)
    print(id,[(k,[np.round(row[i]['gain'],2).tolist() for i in ['pairs','pade','both']],np.round(row['extra'],3)) for k,row in out['results'].items()],flush=True)
if __name__=='__main__':
    for id in ['S74','S114']:main(id)
