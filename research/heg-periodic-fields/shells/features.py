from pathlib import Path
import numpy as np, ctypes as ct,sys,json
cache=Path('../banks')
dest=Path('shells/data')
lib=ct.CDLL('./shells/moments.so')
lib.moments.argtypes=[ct.c_int]*3+[ct.c_double]*4+[ct.c_void_p]*2
lib.moments.restype=None
a2=np.sqrt(2*np.pi/np.sqrt(3))
a3=np.sqrt(3)/2*(8*np.pi/3)**(1/3)
old=(a2,3.3,1.)
def narrow(d):
    a,rc=(a2,2.75) if d==2 else (a3,2.4)
    return a,rc,rc-a
def feat(x,d,win,L=None):
    x=np.ascontiguousarray(x,dtype=float)
    n=x.shape[-1]//d
    if L is None:L=(np.pi*n*(4/3 if d==3 else 1))**(1/d)
    assert L>=win[1]
    y=np.empty((len(x),13,x.shape[-1]+1))
    lib.moments(d,n,len(x),L,*win,x.ctypes.data,y.ctypes.data)
    return y
def coords(tag):
    d=3 if tag in ['checkQ','qdraw','tcsQ'] or tag.startswith('14_') else 2
    rs=int(tag[3:5]) if tag.startswith('14_') else (20 if tag.endswith('_20') else 30)
    if tag in ['qdraw','tcsQ']:
        z=np.load(cache/('targetqdraw.npz' if tag=='qdraw' else 'targetcheckQ.npz'));x=z['x'];e=z['e'];u=z['delta'];wt=np.exp(2*u[:,0]);U=u[:,1:]
        e=e+5e5/14/rs**2*(U*U).sum(1).reshape(e.shape)
    elif tag=='fresh26' or d==3:
        z=np.load(cache/(('walk' if tag.startswith('14_') else '')+tag+'.npz'))
        x=z['x'];e=z['e'].reshape(x.shape[:2])
        if tag.startswith('14_'):x=x[:,::2];e=e[:,::2]
        wt=np.ones(e.size);U=np.zeros((e.size,x.shape[-1]))
    else:
        y=np.load(cache/(tag+'.npy'));x=y[:,:,7:];e=y[:,:,5];wt=np.ones(e.size)
        U=np.load(cache/('U'+tag+'.npy'))
    return x.reshape(e.size,-1),e,wt,U,rs,d
def prepare(tag):
    x,e,wt,U,rs,d=coords(tag)
    k=5e5/(x.shape[1]//d)/rs**2
    F=[];Q=[];C=[]
    for i in range(0,len(x),192):
        z=np.concatenate([feat(x[i:i+192],d,w) for w in [old,narrow(d)]],1)
        g=z[:,:,1:]
        F.append(z[:,:,0].copy());Q.append(k*(g@g.transpose(0,2,1)));C.append(k*(g@U[i:i+len(z),:,None])[:,:,0])
    np.savez(cache/('star'+tag),f=np.vstack(F),q=np.vstack(Q),c=np.vstack(C),e=e,wt=wt)
    print(tag,'ready',flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:prepare(tag)
