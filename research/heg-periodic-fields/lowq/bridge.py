"""Cross-evaluate all radial transfers, within one fixed determinant twist only."""
from prospect import *
from start import bank
def evaluate(j):
    fn=ct.CDLL('./lowq/tri128.so').fermion;fn.argtypes=lib.fermion.argtypes;fn.restype=None
    t=twists[j];n=N
    F=(occupy(t)+np.array(t)*.5)@B
    half=F[(F[:,0]>1.e-9)|((abs(F[:,0])<=1.e-9)&(F[:,1]>0))]
    co=np.array(result('altinterpfluid64_32')[-1]['params'])
    site=np.r_[half.ravel(),json.load(open('return/weights.json'))['74_20']['base'][-1]/20,co[-16:]]
    banks=np.stack([bank('dens128_'+str(r)+'_'+str(j)) for r in range(30,34)])
    x=np.ascontiguousarray(banks[:,:,:,7:].reshape(-1,n*2));out=[];ds=[]
    for r in range(30,34):
        P=co[:-16].copy();P[1:40]*=np.sqrt(r/32);P[42:73]*=np.sqrt(r/32);P[[39,72]]*=n/64
        y=np.empty((len(x),3+n*2))
        fn(2,n,r,P.ctypes.data,site.ctypes.data,0,len(x),0,1,1,.149,x.ctypes.data,y.ctypes.data,None)
        a=y[:,0].reshape(banks.shape[:3]);idx=r-30
        ds.append(abs(a[idx]-banks[idx,:,:,0]).max())
        print(j,r,ds[-1],flush=True)
        assert ds[-1]<1.e-6
        assert (y[:,2]==banks[:,:,:,1].ravel()).all()
        out.append(2*a)
    np.savez(cache/('cross'+str(j)+'.npz'),log=np.stack(out,-1),check=ds)
if __name__=='__main__':
    for j in (0,1):evaluate(j)
