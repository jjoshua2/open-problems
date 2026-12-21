"""Four tied orbital products. Project reflection and spin exchange on balanced samples."""
from front import *
from scipy.optimize import brentq
from scipy.special import expit
from scipy.linalg import eigh
def evaluate(m,key,idx):
    y=bank(key)[:,::2];l=[];e=[];s=[]
    for v in ('AA','BB','AB','BA'):
        setocc(m,v)
        a,b,c=m.evalenergy(m.p,y)
        l.append(a);s.append(b);e.append(c)
    np.testing.assert_allclose(l[idx],y[:,:,0],atol=1.e-7,rtol=0)
    np.testing.assert_allclose(e[idx],y[:,:,5],atol=1.e-5,rtol=0)
    np.testing.assert_equal(s[idx],y[:,:,1])
    a,b,c,d=l
    np.testing.assert_allclose(a+b,c+d,atol=1e-7,rtol=0)
    assert np.all(s[0]*s[1]==s[2]*s[3])
    # Reflection permutes AA,BB and AB,BA. Spin exchange swaps AB and BA.
    return np.stack(l,2),np.stack(s,2),np.stack(e,2)
def solve(A,C):
    zero=A[2][:,:,0].mean()
    def fold(bank):
        l,s,e=bank
        a,b,c,d=np.moveaxis(l,2,0)
        logp=np.logaddexp(2*a,2*b);logq=np.logaddexp(2*c,2*d)
        return l,s,e-zero,logp,logq
    banks=list(map(fold,[A,C]))
    def run(skip=None):
        def rows(i):
            n=len(banks[i][0]);ids=np.arange(n)
            return ids[ids!=skip[1]] if skip and i==skip[0] else ids
        delta=[(t[4]-t[3])[rows(i)].ravel() for i,t in enumerate(banks)]
        shift=brentq(lambda c:expit(delta[0]-c).mean()-expit(c-delta[1]).mean(),-100.,100.)
        Sm=np.zeros((4,4));H=Sm.copy()
        for i,(l,s,e,a,c) in enumerate(banks):
            den=np.logaddexp(a,c-shift)
            v=2*s*np.exp(l-.5*(den[:,:,None]+np.array([0,0,shift,shift])))
            w=v[rows(i)].reshape(-1,4);z=(v*e)[rows(i)].reshape(-1,4)
            Sm+=.5*w.T@w/len(w);H+=.5*w.T@z/len(w)
        perms=[[0,1,2,3],[1,0,3,2],[0,1,3,2],[1,0,2,3]]
        def sym(v):return np.mean([v[np.ix_(p,p)] for p in perms],axis=0)
        S=sym(Sm);T=sym((H+H.T)*.5)
        K=T[0,0]/S[0,0]
        def score(v):
            w=np.array(v);return w@T@w/(w@S@w)
        R=np.array([[1,1,0,0],[0,0,1,1]])
        ev,U=eigh(R@T@R.T,R@S@R.T)
        return dict(logRatio=shift,mix=2*expit(delta[0]-shift).mean(),AA=K+zero,AB=score([0,0,1,0])+zero,
            relativeAB=K-score([0,0,1,0]),evenAA=K-score([1,1,0,0]),oddAA=K-score([1,-1,0,0]),
            evenAB=K-score([0,0,1,1]),oddAB=K-score([0,0,1,-1]),bestEven=K-ev[0],coupling=T[0,2]-K*S[0,2],
            residualAsymmetry=np.max(abs(sym(H-H.T))),offdiag=S[0,2])
    val=run();se={k:0. for k in val}
    for i,t in enumerate(banks):
        n=len(t[0]);arr=[run((i,j)) for j in range(n)]
        for k in val:se[k]+=(n-1)*np.var([v[k] for v in arr])
    return {k:[v,np.sqrt(se[k])] for k,v in val.items()}
if __name__=='__main__':
    m=frontier()
    ans=solve(evaluate(m,'alt2'+m.tag,0),evaluate(m,'opposite32',2))
    print(ans);dump('parity',ans)
