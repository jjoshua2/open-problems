"""Parity matrix elements of the orientational field and the exact free filled-sea answer."""
import numpy as np
import json
from itertools import product
from pathlib import Path
from scipy.special import jv
def free(m,order=160):
    # Fourier transform of the complex bond harmonic against the exchange hole.
    R,p=(3.6,3) if m==2 else (3.1,5)
    n=64;L=np.sqrt(2*n*np.pi/np.sqrt(3))*np.array([[1.,0],[.5,np.sqrt(.75)]])
    recip=2*np.pi*np.linalg.inv(L.T)
    v=(np.array(list(product(range(7),range(-6,7))))+[.5,0])@recip
    ix=np.argsort(np.round((v*v).sum(1),10),kind='stable')
    v=np.r_[v[ix[:16]],-v[ix[:16]]]
    d=v[:,None]-v[None];ang=np.arctan2(d[:,:,1],d[:,:,0])
    r,w=np.polynomial.legendre.leggauss(order);r=(r+1)*R/2;w=w*R/2
    peak=R*np.sqrt(m/(m+2*p))
    b=(r/peak)**m*((1-(r/R)**2)/(1-(peak/R)**2))**p
    val=2*np.pi*(1j**m)*np.exp(1j*m*(ang+np.pi/6))*(jv(m,np.linalg.norm(d,axis=2)[:,:,None]*r)@(r*b*w))
    return -val.sum()/(n*np.linalg.det(L))
def stat(a):
    m=a.mean(1);return np.r_[m.mean(),(m.sum()-m)/(len(m)-1)]
def pair(q):return [q[0],q[1:].std()*np.sqrt(len(q)-2)]
def analyze(id):
    z=np.load('../banks/form'+id+'.npz');O=z['odd'];P=z['even']
    u,v=O[:,:,0],P[:,:,0];Su,Sv=stat(u*u),stat(v*v)
    def e(k):return stat(z[k+'H'][:,0,0,None])
    gap=e('even')/Sv-e('odd')/Su
    R={'evenMinusOdd':pair(gap),'overlap':pair((Sv-Su)/2)}
    for i,name in [(2,'charge2'),(4,'spin2'),(6,'charge6')]:
        # An odd field interchanges even and odd normalizations pointwise.
        q=(O[:,:,i]*v+P[:,:,i]*u)/128
        np.testing.assert_allclose(O[:,:,i],v*q*64,atol=1.e-9)
        T=stat(q*u*v)/np.sqrt(Su*Sv)
        # Under AA sampling, odd Q can be averaged directly or by reflection pooling.
        R[name]=dict(AA=pair(stat(q)),AApooled=pair(stat(u*v*q)),matrix=pair(T),rms=np.sqrt(stat(q*q)[0]),
                     avoidCrossingAt=abs(gap[0]/(2*T[0])))
    return R
if __name__=='__main__':
    out={id:analyze(id) for id in ['F30','F31','F32','F33']}
    for m in [2,6]:
        q=free(m);assert abs(q-free(m,96))<1.e-12;out['free'+str(m)]=[q.real,q.imag]
    Path('joint/data/field.json').write_text(json.dumps(out,indent=1)+'\n')
    for k,v in out.items():
        if k.startswith('F'):print(k,v['evenMinusOdd'],v['spin2'],v['charge2'])
        else:print(k,v)
