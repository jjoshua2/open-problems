from directrun import *
def runstar():
    tag='star74'
    a=np.load('shells/star74_30.npz');b=a['base']
    p=np.zeros(154);p[:2]=[2,1];p[34]=1;p[37:100]=a['angular'].ravel()
    m=json.load(open('melt/data/frozen.json'));w=np.array(m['models']['local'])
    z=np.r_[p,w[[0,2,4]],-w@m['mu']]
    c=json.load(open('shells/data/draw.json'));u=np.array(c['weight'])
    t=compact(tag);z=np.r_[z,u,-u@c['mu'],t]
    obj=ct.CDLL('./exchange/star.so')
    obj.sample.argtypes=[I,I,I,D,V,I,I,I,I,I,D,V,V,V,V];obj.sample.restype=None
    def apply(x,p):
        v=np.empty((len(x),154))
        obj.sample(2,74,37,30,b.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,v.ctypes.data,p,None)
        return v
    y=info(tag)[0];x=np.ascontiguousarray(y[:,:8,7:].reshape(-1,148))
    A=apply(x,z.ctypes.data);B=apply(x,None);q=calc(x,2,74,False)
    m=t[:20]@q[:,np.r_[0:10,20:30]];l=np.arcsinh(m[:,0]+t[-3]);log=l+np.tanh(l)**3/6
    np.testing.assert_allclose(A[:,0]-log,y[:,:8,0].ravel(),atol=1.e-6,rtol=0)
    g=A[:,6:]-B[:,6:];K=5e5/(74*900)
    np.testing.assert_allclose(B[:,5]+K*(g*g).sum(-1),A[:,5],atol=1e-6,rtol=0)
    seed=78174030;h=(16,768);Y=np.empty((*h,155))
    obj.sample(2,74,37,30,b.ctypes.data,seed,h[0],2600,h[1],6,.21*(14/74)**.15,None,Y.ctypes.data,z.ctypes.data,None)
    ans=desc(Y);del ans['T'],ans['JF'],ans['balance']
    b=stat(y[:,:,5]);E=ans['E'];gain=[b[0]-E[0],np.hypot(b[1],E[1])]
    assert ans["rhat"]<1.05 and abs(ans["groups"])<6 and np.isfinite(Y).all()
    print(ans,gain,flush=True)
    dump('dipstar74',dict(stats=ans,baseline=b,gain=gain,seed=seed,shape=h,patch=t.tolist()))
    np.save(cache/'dipstar74',Y)
if __name__=='__main__':runstar()
