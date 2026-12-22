"""Pre-sampling predictions. No N=128 samples read here. Transfer within-twist responses through common angular bins."""
import spin as sp
from cells import a
from law import get
import numpy as np,json
from pathlib import Path
N=128;U=np.array([[12,-8],[-2,12]])
L=U@a;B=2*np.pi*np.linalg.inv(L.T)
twists=[[1,0],[1,1]]
def modes(B):
    g=np.array([z for z in sp.grid if tuple(z)>(0,0) and np.linalg.norm(z@B)<9],dtype=np.int32)
    k=g@B;q=np.linalg.norm(k,axis=1)
    return g,q,-2/N*sp.W(q)*np.exp(2j*(np.angle(k[:,0]+1j*k[:,1])+np.pi/6))
def occupy(t):
    z=sp.grid;v=(z+np.array(t)*.5)@B
    ix=np.argsort((v*v).sum(1));assert np.linalg.norm(v[ix[64]])>np.linalg.norm(v[ix[63]])+1.e-6
    return z[ix[:64]]
def free(t):
    occ=set(map(tuple,occupy(t)))
    return np.array([1.-sum((i+l,j+h) in occ for i,j in occ)/64 for l,h in g])
g,q,v=modes(B)
def basis(q,v):
    return np.column_stack([v*((q>=l)&(q<u)) for l,u in zip(sp.bins,sp.bins[1:])])
def data(x):
    f=np.array([free(t) for t in twists]);return (f[1]-f[0])@x
def freeze():
    s,F=get(32,145100000);R=(sp.mask@F.mean((0,1)))/(sp.mask@s.mean(0))
    V=basis(sp.q,sp.weights());W=basis(q,v)
    cov=0.
    for key in ['sp3210_145100000','sp3211_145101000','sp3201_145102000']:
        Y=sp.structure(sp.bank(key)).reshape(-1,len(V))@V
        Z=np.r_[Y.real-Y.real.mean(0),Y.imag-Y.imag.mean(0)]
        cov+=Z.T@Z
    T=np.linalg.solve(cov[:5,:5],cov[:5,5:])
    X=data(W);assert abs(X[5:]).max()<1.e-12
    low=X[:5]*R[:5]**3;high=low@T
    out=dict(N=N,cell=U,twists=twists,rs=32,bins=sp.bins,seed=[184128010,184128110],spec=[16,608,3400,6],
             reference='120 first stream',primary='Im 11 minus 10, q < 3 and 3 to 9',scale=R,T=T,
             free=sp.parts(X),predict=sp.parts(np.r_[low,high]),total=sp.parts([low.sum(),high.sum()]))
    print(out['total'],flush=True)
    Path('lowq/data/forecast128.json').write_text(json.dumps(out,indent=1,default=lambda x:x.tolist())+'\n')
if __name__=='__main__':freeze()
