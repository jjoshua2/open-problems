"""Split the gradient consistency check into positive-factor and nodal terms."""
from rule import *
from scipy.special import expit
def run():
    g,c,o,s=init('74_10')
    import targets
    xs=[]
    for flag in ('False','True'):
        p=cache/('gradwalk74_10'+flag+'.npy')
        xs.append(np.load(p if p.exists() else cache/'gradwalk74_10.npy'))
    a=np.concatenate(xs)
    h=a.shape[:2];x=a[:,:,7:].copy().reshape(-1,148)
    z=layer(g,c,o,x)
    K=5e5/g.r**2/g.n
    result={}
    for key in ['shift','parent']:
        lib=ct.CDLL('./modes/'+key+'.so')
        lib.sample.argtypes=targets.native.sample.argtypes;lib.sample.restype=None
        d=np.empty((len(x),303))
        lib.sample(2,74,37,g.r,g.p.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,d.ctypes.data,None,None)
        l=d[:,0]+d[:,1]+z[:,0]
        w=np.exp(2*(l-a[:,:,0].ravel()))
        if key=='shift':assert abs(w-1).max()<1e-7
        S=d[:,6:154]+z[:,2:]
        D=d[:,155:]-d[:,6:154]
        D2=(D*D).sum(1)
        assert np.allclose(D2,d[:,4])
        amp=-K*(d[:,2]+z[:,1]+2*(S*(S+D)).sum(1))
        nod=-K*(d[:,3]+2*(D*(S+D)).sum(1))
        diff=amp+nod
        def score(y):
            b=np.stack([w,w*y],1).reshape(*h,2)
            return pair(b,np.stack([np.ones(h),np.zeros(h)],2))
        report=dict(total=score(diff),smooth=score(amp),det=score(nod),worst=float(diff.min()),max=float(diff.max()),med=np.median(d[:,1]))
        for off in [-2,-1,0]:
            H=expit(2*(d[:,1]-report['med']-off))
            masked=H*nod-2*K*H*(1-H)*D2
            report[str(off)]=dict(gap=score(amp+masked),det=score(masked),mean_gate=np.mean(H))
        for idx,q in enumerate([diff.reshape(h)[:24],diff.reshape(h)[24:]]):
            if key=='shift':
                name='langevin' if not idx else 'replicate'
                ref=json.load(open(root/'data'/(name+'74_10.json')))['kinetic_gap']
                np.testing.assert_allclose(se(q),ref,atol=1e-6)
        print(key,report,flush=True)
        result[key]=report
    save('gap74',result)
if __name__=='__main__':run()
