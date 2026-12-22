"""Check the selected (0,3) mode on swap chains, independent of the four discovery runs."""
from window import *
from prospect import result,lib as ferm
def confirm(j):
    fn=ct.CDLL('./lowq/tri128.so').fermion;fn.argtypes=ferm.fermion.argtypes;fn.restype=None
    t=fc.twists[j];n=128
    F=(fc.occupy(t)+np.array(t)*.5)@fc.B
    half=F[(F[:,0]>1.e-9)|((abs(F[:,0])<=1.e-9)&(F[:,1]>0))]
    co=np.array(result('altinterpfluid64_32')[-1]['params'])
    site=np.r_[half.ravel(),json.load(open('return/weights.json'))['74_20']['base'][-1]/20,co[-16:]]
    tag='sw128_'+str(j);A=bank(tag);x=np.ascontiguousarray(A[:,:,7:].reshape(-1,n*2))
    p=np.array([0,3])@fc.B
    S=(abs(np.exp(1j*(x.reshape(-1,n,2)@p))@np.r_[np.ones(64),-np.ones(64)])**2/n).reshape(A.shape[:2])
    obs=np.load(cache/('omega'+tag+'.npz'))
    idx=np.flatnonzero((fc.g==[0,3]).all(1))[0]
    assert np.max(abs(S.mean(1)-obs['S'][:,idx]))<1.e-9
    V=np.stack([S,obs['sb'][:,:,1],obs['sb'][:,:,3]],-1)
    vals=[];ess=[]
    for r in range(30,34):
        P=co[:-16].copy();P[1:40]*=np.sqrt(r/32);P[42:73]*=np.sqrt(r/32);P[[39,72]]*=n/64
        y=np.empty((len(x),3+n*2))
        fn(2,n,r,P.ctypes.data,site.ctypes.data,0,len(x),0,1,1,.149,x.ctypes.data,y.ctypes.data,None)
        assert (y[:,2]==A[:,:,1].ravel()).all()
        d=y[:,0].reshape(S.shape)-A[:,:,0]
        if r==32:assert abs(d).max()<1.e-8
        w=np.exp(2*(d-d.max()))[:,:,None];vals.append(jack(w*V)/jack(w));ess.append(w.mean()**2/(w*w).mean())
        print(j,r,ess[-1],flush=True)
    return np.stack(vals,1),ess,check(S)
if __name__=='__main__':
    (a,ca,za),(b,cb,zb)=map(confirm,[0,1])
    z=(a+b)/2
    out=dict(names=['03','under1','upper'],values=est(z),ess=[ca,cb],split=[za,zb],
       middle=est((z[:,1]+z[:,2]-z[:,0]-z[:,3])/2),slope=est(z[:,3]-z[:,0]))
    print(out);write('confirm',out)
