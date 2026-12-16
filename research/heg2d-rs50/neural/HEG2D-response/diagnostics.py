# SPDX-License-Identifier: Apache-2.0
"""Zero-amplitude optimality test, chain resampling, and endpoint cross-checks."""
from analyze import case,plain,densities,strengths,stats,np,save,Path,evaluate,blocks
from response import moments,reference,matrix,weights,solve
import json

def certificate(r):
    g,b,c=moments(r)
    h=b+.01*np.diag(b.diagonal())
    assert np.linalg.eigvalsh(h).min()>0.
    z=g-2*h@reference
    dual=np.array([[z[2],4*z[3]],[4*z[3],z[1]-z[2]]])
    return np.array([z[0],np.linalg.eigvalsh(dual).min()])

def bootstrap(r):
    # Sum unnormalized statistics by chain once. All draws use the same log shift.
    y=evaluate(r,reference)
    F,M,K=r[2:]
    w=weights(y[:,:,0])
    E=y[:,:,1]-np.mean(y[:,:,1])
    Z=F-F.mean((0,1))
    def totals(v):return np.einsum('ij,ij...->i...',w,v)
    n=len(w)
    counts=np.random.default_rng(6993).multinomial(n,np.ones(n)/n,size=1000)
    def avg(v):
        return (counts@totals(v).reshape(n,-1))/(counts@w.sum(1))[:,None]
    g=avg(M+2*K@reference+2*Z*E[:,:,None])-2*avg(E)*avg(Z)
    h=avg(K).reshape(-1,4,4)
    i=np.arange(4)
    h[:,i,i]*=1.01
    z=g-2*h@reference
    eig=z[:,1]/2-np.hypot(z[:,2]-z[:,1]/2,4*z[:,3])
    return float(np.mean((eig>=0)&(z[:,0]>=0)))
def run():
    data={}
    for k in plain+[f'n{rs}_{a}' for rs in densities for a in strengths]:
        rs,r,b=case(k)
        n=len(b)//2
        pilot=tuple(x[:n] for x in r)
        check=tuple(x[n:] for x in r)
        cert=certificate(pilot)
        x=solve(pilot)
        assert (min(cert)>=0)==(np.linalg.norm(x)<1.e-8)
        p=bootstrap(pilot)
        m=stats(b)
        data[k]=dict(dual=cert.tolist(),bootstrap=p,second_half_dual=certificate(check).tolist(),
                     start=[m[0],max(blocks(m[1]),(len(b)-1)*m[2].std(ddof=1)/np.sqrt(len(b)))],ess=m[3])
        print(k,cert.round(2),p,certificate(check).round(2))
    prior=json.loads(Path('../HEG2D-repair/repair.json').read_text())
    for k,s in [('cap','1.0'),('zero','0.0')]:
        d=data['n50_'+s]
        m,e=d['start']
        old=prior[k]['all']
        d['minus_direct']=[m-old['energy'],np.hypot(e,old['se'])]
        print(k,d)
    return data
if __name__=='__main__':save('diagnostics.json',run())
