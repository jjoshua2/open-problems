"""Exploratory search over low spin modes. Symmetric block null calibrated by enumerating sign flips."""
from window import *
def scan(n):
    B,g,q,*_=basis(n);lo=q<3
    y=[]
    for r in range(30,34):
        tags=['fF'+str(r)] if n==64 else ['dens128_'+str(r)+'_'+str(i) for i in [0,1]]
        y.append(np.mean([np.load(cache/('omega'+tag+'.npz'))['S'][:,lo] for tag in tags],0))
    y=np.array(y)
    assert y.shape[1]==16
    # Average starting groups within each density in expectation. Sign symmetry is an assumption.
    R=1.-2.*((np.arange(32768)[:,None]>>np.arange(16))&1)
    out={}
    for name,c in [('middle',[-.5,.5,.5,-.5]),('peak31',[-.5,1,-.5,0]),('peak32',[0,-.5,1,-.5])]:
        X=np.einsum('i,ijk->jk',c,y);t=X.mean(0)/(X.std(0,ddof=1)/4)
        h=np.argmax(abs(t))
        # At fixed sum of squares studentized |t| increases monotonically with |sum|.
        M=np.max(abs(R@X)/np.linalg.norm(X,axis=0),axis=1)
        p=(M>=M[0]-1.e-10).mean()
        out[name]=dict(modes=len(t),mode=g[lo][h],q=q[lo][h],z=t[h],values=[stat(v[:,h]) for v in y],maxP=p)
        print(n,name,len(t),g[lo][h],q[lo][h],t[h],p,flush=True)
    return out
if __name__=='__main__':write('scan',{str(n):scan(n) for n in [64,128]})
