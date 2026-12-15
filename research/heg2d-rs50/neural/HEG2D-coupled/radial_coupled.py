# SPDX-License-Identifier: Apache-2.0
"""Finite charge and spin kernels, with pair-field inner products for three-body amplitudes."""
from push_coupled import *
widths=np.array([.65,1.,1.6,2.5,4.,6.5])
modes=[(s,b) for s in range(2) for b in widths]
M=len(modes)
I,J=np.triu_indices(M)
P=M+len(I)
unit=4096.
radial=CDLL(str((here/'radial.so').resolve())).radial
radial.argtypes=[c_int,c_double,c_int]+[c_void_p]*6
radial.restype=None
def fields(x,v):
    x=np.ascontiguousarray(x,dtype=float)
    v=np.ascontiguousarray(v,dtype=float)
    n=len(x)
    assert x.shape==(n,26,2) and v.shape==(n,52)
    U=np.empty((M,n));g=np.zeros((M,n,52));h=np.zeros((M,n,52,52));d=np.zeros_like(h)
    for i,(s,b) in enumerate(modes):
        radial(s,b,n,*(a.ctypes.data for a in (x,v,U[i],g[i],h[i],d[i])))
    return [z.swapaxes(0,1) for z in (U,g,h,d)]
def amplitudes(U,g,h):
    pairs=gram(g,g)[:,I,J]*unit
    cross=(h@g.transpose(0,2,1)[:,None]).swapaxes(2,3)
    B=(cross[:,I,J]+cross[:,J,I])*unit
    grad=(192*np.pi**2*np.tile(widths,2))[None,:,None]*g
    return np.c_[U,pairs],np.concatenate([grad,B],1)
def deriv(row):
    x,u,v,e,w,log=row
    U,g,h,d=fields(x,v)
    F,G=amplitudes(U,g,h)
    lin,quad=coulomb(x,g.transpose(0,2,1))
    tr=np.trace(h,axis1=2,axis2=3)
    dg=np.trace(d,axis1=2,axis2=3)
    hu=(h@u[:,None,:,None])[...,0]
    a,b=h.reshape(len(x),M,-1),d.reshape(len(x),M,-1)
    hd=gram(a,b)
    l=np.c_[2*F,tr]
    ll=-gram(a,a)
    c=np.c_[2*(G*(u-v)[:,None]).sum(2)/DEN,lin-(2*(hu*u[:,None]).sum(2)+dg)/DEN]
    cc=np.zeros((len(x),P+M,P+M))
    cc[:,:P,:P]=2*gram(G,G)/DEN
    cc[:,:P,P:]=-4*gram(G,hu)/DEN
    cc[:,P:,:P]=cc[:,:P,P:].transpose(0,2,1)
    cc[:,P:,P:]=quad+(6*gram(hu,hu)+hd+hd.transpose(0,2,1))/DEN
    return l,ll,1e6*c,1e6*cc
def chunk(t):
    s,i=t
    row=get(s)
    log=row[5]
    prob=softmax(log)
    avg=prob@row[3]
    grad=[]; means=[]; H=0;V=0
    for j in range(i,i+1200,24):
        sl=slice(j,j+24)
        l,ll,c,cc=deriv(block(row,sl))
        p=prob[sl]
        e=row[3][sl]-avg
        r=c+l*e[:,None]
        V+=l.T@(p[:,None]*l)
        cross=r.T@(p[:,None]*l)
        h=(p@cc.reshape(len(p),-1)).reshape(P+M,P+M)+cross+cross.T-l.T@((p*e)[:,None]*l)
        h[P:,P:]+=((p*e)@ll.reshape(len(p),-1)).reshape(M,M)
        H+=h
        means.append(p@l)
        grad.append(p[:,None]*r)
    return np.concatenate(grad),np.sum(means,0),H,V
def run():
    with ProcessPoolExecutor(5) as pool:
        jobs=pool.map(chunk,[(s,i) for s in train for i in range(0,9600,1200)])
        for s in train:
            grad,m,h,v=zip(*(next(jobs) for _ in range(8)))
            grad=np.concatenate(grad)
            a,b=grad.sum(0),np.sum(m,0)
            H=np.sum(h,0)-np.outer(a,b)-np.outer(b,a)
            V=np.sum(v,0)-np.outer(b,b)
            np.savez(here/f'metric{s}.npz',a=a,H=H,V=V,grad=grad.reshape(24,400,-1).sum(1))
            print(s,np.round(a[:M],3),np.round(a[P:],3),flush=True)
if __name__=='__main__':run()
