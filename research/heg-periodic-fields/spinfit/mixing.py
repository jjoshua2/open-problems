"""Recover the missing high-q contrast by weighting a band-limited conditional spin pair function."""
from law import *
def measure(r,seed,nt):
    # Pair distribution Fourier transform. g_c(0) here denotes the zero reciprocal vector.
    charge=np.load(cache/('rhoC'+str(seed)+'.npy'));n=120
    def kernel(lo):
        u=np.r_[[[0,0]],g[lo]];v=np.r_[[[0,0]],g]
        A=np.zeros((161,161))
        for a in [g,-g]:A[a[:,0],a[:,1]]=(charge-1)/n
        A[0,0]=(n-1)/n
        def getc(h):return A[h[:,:,0],h[:,:,1]]
        H=getc(v[:,None]-u)+getc(v[:,None]+u)
        H[:,0]*=.5
        return H,np.r_[True,lo]
    src,F=get(r,seed,nt)
    ss=F.mean((0,1));scale=(mask@ss)/(mask@src.mean(0))
    out={}
    for cut in [3.,2.5,2.8,3.25]:
        lo=q<cut;H,L=kernel(lo)
        # Conditional interpolation at zero and all low Fourier vectors.
        T=np.linalg.solve(H[L].T,H.T).T[1:,1:]
        # Orthogonality checks for the low modes.
        assert abs(T[lo]-np.eye(sum(lo))).max()<1e-7
        for test in ([145100000,146100000] if r==32 else [seed]):
            _,A=get(r,test,nt)
            for label,i,j in ([('11-01',1,2),('11-10',1,0),('01-10',2,0)] if nt==3 else [('11-10',1,0)]):
                v=weights();delta=A[i]-A[j];x=(src[i]-src[j])*(scale**3@mask)
                B0=delta[:,lo]@T.T;C0=T@x[lo]
                rec=dict(condition=np.linalg.cond(H[L]),gain=np.linalg.norm(T[~lo],2))
                for name,reg in [('tail',(q>=3)),('wing',(q>=3)&(q<3.6)),('peak',(q>=3.6)&(q<4.2)),('high',(q>=4.2)),('total',q>0)]:
                    w=v*reg
                    rec[name]=dict(obs=summary(delta@w),predict=summary(B0@w),res=summary((delta-B0)@w),
                        raw=parts(x@w),mix=parts(C0@w))
                out[str((cut,test,label))]=rec
                if label=='11-01' or nt==2:
                    a=rec['tail'];print(r,cut,test,label,np.round(np.r_[a['obs'][1],a['predict'][1],a['res'][1],a['mix'][1]]*1e3,4),flush=True)
    Path('spinfit/data/mixing'+str(r)+'.json').write_text(json.dumps(out,indent=1,default=lambda x:x.tolist())+'\n')
if __name__=='__main__':
    for z in [(32,145100000,3),(10,157100000,2),(20,157200000,2)]:measure(*z)
