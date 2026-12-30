import ctypes as C
import time, json, numpy as np
lib=C.CDLL('./spin.so')
ptr,integer=C.c_void_p,C.c_int
lib.init.argtypes=[C.c_char_p]
lib.draw.argtypes=[integer]*5+[ptr]*4
lib.act.argtypes=[integer,ptr,ptr,integer,integer,C.c_long,ptr]
lib.checkrows.argtypes=[integer,ptr,ptr]
lib.draw.restype=lib.act.restype=lib.checkrows.restype=None
def bind(n):
    assert not lib.init(f'{n}state.dat'.encode())
    return np.fromfile(f'{n}state.dat',dtype='<f8',count=4,offset=8)
def draw(n,chains,seed,steps,warm=160,burn=96):
    r=np.random.default_rng(seed)
    x=np.stack([r.permutation(np.repeat([1,-1],n//2)) for _ in range(chains)]).astype(np.int32)
    raw=np.full((chains,steps,6),np.nan)
    xs=np.zeros((chains,steps,n),np.int32)
    stats=np.zeros((chains,7))
    lib.draw(chains,seed,warm,burn,steps,*[a.ctypes.data for a in (x,raw,xs,stats)])
    assert np.isfinite(raw).all() and not stats[:,5].any() and (np.abs(xs)==1).all() and (xs.sum(-1)==0).all()
    assert (stats[:,2:4].sum(1)>0).all()
    return raw,xs,stats
def act(x,pilot,arm,edges,seed):
    x=np.ascontiguousarray(x,np.int32)
    pc=np.ascontiguousarray(pilot,np.float64)
    assert len(pc)==5 and pc[1]>0 and pc[4]>0 and arm in (1,2,3) and edges>=0
    out=np.empty((len(x),2,27))
    lib.act(len(x),x.ctypes.data,pc.ctypes.data,arm,edges,seed,out.ctypes.data)
    assert np.isfinite(out).all()
    return out
def cal(raw,m):
    e,r,_,a,_,v=raw.reshape(-1,6).T
    w=1/(a*a+.02*(1+r)+.002*v*v)
    w=w/w.sum()
    u=e-m
    mu=w@u
    var=w@((u-mu)**2)
    slope=(w@(v*(u-mu)))/var
    intercept=w@v-slope*mu
    return [mu,np.sqrt(var),intercept,slope,np.sqrt(w@((v-intercept-slope*u)**2))]
def reference(n):
    cfg=np.load(f'{n}configs.npz')
    x=np.ascontiguousarray(cfg['x'],np.int32)
    out=np.empty((len(x),6))
    lib.checkrows(len(x),x.ctypes.data,out.ctypes.data)
    rel=np.max(np.abs(np.expm1(out[:,0]+1j*np.pi*(out[:,1]<0)-cfg['logpsi'])))
    print('fixture',n,len(x),rel)
    assert rel<1.e-6
    return x,out
def smoke(n):
    t,m,s,w=bind(n)
    print('params',n,t,m,s,w)
    x,out=reference(n)
    start=time.process_time()
    raw,xs,stats=draw(n,16,60100+n,64)
    pc=cal(raw,m)
    print('pilot',n,pc,'cpu',time.process_time()-start)
    for arm,edges in [(1,8),(2,8),(3,2),(2,0),(3,0)]:
        start=time.process_time()
        a=act(xs[:,0],pc,arm,edges,68100+n)
        delta=abs(a[:,0,1]/a[:,0,0]+m-raw[:,0,0]).max()
        print('action',n,arm,edges,'sec/row',(time.process_time()-start)/len(a),'drift',delta)
        assert delta<1.e-5
if __name__=='__main__':
    for n in (64,96):smoke(n)
