"""Translation invariant structure factors on direct samples, before crystal projection."""
from compete import *
import forecast128 as fc
def analyze(key):
    y=bank('race'+key);n=(y.shape[2]-7)//2
    t=load(key);up=int((t['p'] if n==128 else t['history'][-1]['p'])[99])
    L=fc.L if n==128 else 8*fc.a
    B=2*np.pi*np.linalg.inv(L.T)
    q0=fc.sp.grid@B;norm=np.linalg.norm(q0,axis=1)
    lo=q0[(norm>0)&(norm<1)]
    G=np.array([[1,0],[0,1],[1,1]])@(2*np.pi*np.linalg.inv(fc.a.T))
    assert abs((L@G.T)/(2*np.pi)-np.round((L@G.T)/(2*np.pi))).max()<1.e-8
    qs=np.r_[G,lo]
    mat=[]
    for z in y:
        x=z[:,7:].reshape(-1,n,2)
        f=np.exp(1j*(x@qs.T))
        C=abs(f.sum(1)/n)**2
        S=abs(f[:,:up].sum(1)-f[:,up:].sum(1))**2/n
        mat.append([C[:,:3].mean(),C[:,3:].mean()*n,S[:,3:].mean(),C[:,:3].std()])
    mat=np.array(mat);u=mat.mean(0);s=mat.std(0,ddof=1)/np.sqrt(len(y))
    return dict(bragg=[u[0],s[0]],charge=[u[1],s[1]],spin=[u[2],s[2]],B=G)
if __name__=='__main__':
    z={}
    for k in ['PM32','FM32','stripe32','WCfm32','quarter32','half32','nematic32','split32','LPM0','LPM1','LFM0','LFM1','LWCfm0','LWCfm1']:
        z[k]=analyze(k);print(k,np.round([z[k][a] for a in ('bragg','charge','spin')],6).ravel(),flush=True)
    save('structure',z)
