"""Reconstruct the previous amplitude gradient on the three IBP-only archives."""
from measure import *
def get(tag):
    a=np.load('shells/star74_30.npz');b=a['base']
    p=np.zeros(154);p[:2]=[2,1];p[34]=1;p[37:100]=a['angular'].ravel()
    m=json.load(open('melt/data/frozen.json'));w=np.array(m['models']['local'])
    z=np.r_[p,w[[0,2,4]],-w@m['mu']]
    if tag=='direct74':name='melt/local'
    else:
        name,key=('order/compact','order/data/compact') if tag=='compact74' else ('shells/sampler','shells/data/draw')
        c=json.load(open(key+'.json'));u=np.array(c['weight']);z=np.r_[z,u,-u@c['mu']]
    obj=ct.CDLL('./'+name+'.so');obj.sample.argtypes=[I,I,I,D,V,I,I,I,I,I,D,V,V,V,V];obj.sample.restype=None
    def apply(x,p):
        v=np.empty((len(x),154))
        obj.sample(2,74,37,30,b.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,v.ctypes.data,p,None)
        return v
    y=info(tag)[0];x=np.ascontiguousarray(y[:,:,7:].reshape(-1,148))
    A=apply(x,z.ctypes.data);B=apply(x,None)
    np.testing.assert_allclose(A[:,0],y[:,:,0].ravel(),atol=1e-7,rtol=0)
    g=A[:,6:]-B[:,6:];K=5e5/(74*900)
    np.testing.assert_allclose(B[:,5]+K*(g*g).sum(-1),y[:,:,5].ravel(),atol=1e-6,rtol=0)
    cross=np.vstack([K*(calc(x[l:l+192],2,74,False)[:,:,1:]@g[l:l+192,:,None])[:,:,0] for l in range(0,len(g),192)])
    np.save(cache/('cross'+tag),cross)
    print(tag,np.mean(A[:,5]),np.mean(B[:,5]),flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:get(tag)
