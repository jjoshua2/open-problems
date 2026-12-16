# SPDX-License-Identifier: Apache-2.0
from common import *
from scipy.special import erf,erfc
def table():
    p=np.arange(-3,133)/256
    x,y=np.meshgrid(p,p)
    r=np.hypot(x,y)
    f=-erf(3.5*r)/np.where(r==0,1,r)
    f[r==0]=-7/np.sqrt(np.pi)
    for i in range(-2,3):
        for j in range(-2,3):
            if i or j:
                d=np.hypot(x+i,y+j)
                f+=erfc(3.5*d)/d
    for i in range(8):
        for j in range(-7,8):
            if i or j>0:
                k=np.hypot(i,j)
                f+=2*erfc(np.pi*k/3.5)/k*np.cos(2*np.pi*(i*x+j*y))
    return np.ascontiguousarray(f)
tbl=table()
def energy(x,L):
    fn=ct.CDLL('./radial.so').grid_energy
    fn.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*3
    fn.restype=None
    e=np.empty(len(x))
    assert x.flags.c_contiguous
    fn(len(x),x.shape[1],tbl.ctypes.data,x.ctypes.data,e.ctypes.data)
    return e/(x.shape[1]*L)
def task(arg):
    s,x,u,e=arg
    n,rs,L=dims(s)
    DEN=2*n*L**2
    result={}
    w=energy(x,L)
    for name,scale,am in [('box',1.,1.),('local',n/26,np.sqrt(rs/50))]:
        y=x.copy()
        v=u.copy()
        delta=-np.sum(u*u,axis=1)
        log=np.zeros(len(x))
        for j in range(8):
            f,b,g,H,D=fields(y,v,scale)
            if j==0:
                F,B=features(f,b,g,H,scale,am)
                lin=(u[:,None,:]@B)[:,0,:]
                result[name+'0']=packed(log,e,F,B,np.zeros_like(lin),DEN)
                R=np.concatenate([u[...,None],B],axis=2)
            A=np.eye(2*n)+.125*H
            sign,ld=np.linalg.slogdet(A)
            assert (sign==1).all()
            inv=np.linalg.inv(A)
            R=inv@R
            v=(A@v[...,None])[...,0]
            delta-=.125*np.einsum('nij,nij->n',inv,D)
            log+=ld
            y+=.125*g.reshape(x.shape)
        r,B=R[:,:,0],R[:,:,1:]
        E=e+1.e6*((delta+np.sum(r*r,1))/DEN+energy(y,L)-w)
        result[name+'1']=packed(log,E,F,B,(r[:,None]@B)[:,0]-lin,DEN)
    return result
if __name__=='__main__':
    start=time.time()
    with ProcessPoolExecutor(5) as pool:
        for s in order:
            x,u,e,w=raw(s)
            # Deterministic stride, 160 draws from each of 32 chains.
            args=[(s,x[i:i+64:2].copy(),u[i:i+64:2].copy(),e[i:i+64:2].copy()) for i in range(0,len(x),64)]
            save('map',s,list(pool.map(task,args)))
            print(s,time.time()-start,flush=True)
