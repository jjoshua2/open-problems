from screen import *
def sample():
    g,v,c,*_=bank('14_30-2')
    u=np.array(json.load(open(dest/'quad14_30-2.json'))['results']['charge']['step'][23:27])
    seed=9714030
    libq.simulate.argtypes=libn.simulate.argtypes;libq.simulate.restype=None
    fn=New(g,v,c);fn.sim=libq.simulate;w=np.r_[v,u];fn.args=(*fn.args[:-1],w.ctypes.data)
    x,t=fn.sample(seed,chains=32,count=1536)
    f=amplitude(g,x[:,0],c)
    z=detq(g,x[:,0],w)[:,0]
    err=max(abs(fn(x[:,0])-f[:,0]-z[:,0]))
    assert err<1e-7
    print(t,err,flush=True)
    np.savez(cache/'qdraw',x=x,t=t,seed=seed,err=err)
if __name__=='__main__':sample()
