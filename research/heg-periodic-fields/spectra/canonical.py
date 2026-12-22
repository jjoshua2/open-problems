"""Canonical shrinkage replay. Hold the original training trajectories, curvature and trust caps fixed."""
import inspect
from base import *
from coupled import *
# Use exactly the original curvature, normalization and stabilized Hessian.
prefix=inspect.getsource(solve_step).split('    # Bound both')[0]
exec(prefix.replace('def solve_step','def parts')+'    return locals()\n')
def whiten(z):
    M,G,C,b,d,S,T,R=[z[key] for key in ('M','G2','C','b','b2','S','T','S2')]
    solve=np.linalg.solve;L=np.linalg.cholesky(M);H=np.linalg.cholesky(G)
    U,s,Vt=np.linalg.svd(solve(H,solve(L,C).T).T,full_matrices=True)
    assert s.max()<1
    n=len(s);N=len(z['tr'])
    # Chain influence estimates keep orbital and amplitude gradients correlated.
    def avg(x):return x.reshape(N,-1,x.shape[-1]).mean(1)
    X=avg(z['v']*z['en'][:,None]);Y=avg(z['x']*z['z'][:,None])
    P=solve(L,X.T).T@U;Q=solve(H,Y.T).T@Vt.T
    F=np.c_[(P+Q[:,:n])/np.sqrt(2),(P-Q[:,:n])/np.sqrt(2),Q[:,n:]]
    h=np.r_[1+s,1-s,np.ones(Q.shape[1]-n)]
    delta=F.mean(0);noise=F.var(0,ddof=1)/N
    gamma=np.maximum(0.,1.-noise/np.maximum(delta**2,1.e-30))
    # Null space is freely rotatable, pool its signal and variance to respect this symmetry.
    gamma[2*n:]=max(0.,1-noise[2*n:].sum()/max(1.e-30,delta[2*n:]@delta[2*n:]))
    def propose(k):
        v=-k*delta/h
        a=(v[:n]+v[n:2*n])/np.sqrt(2);u=np.r_[(v[:n]-v[n:2*n])/np.sqrt(2),v[2*n:]]
        t=solve(L.T,U@a);w=solve(H.T,Vt.T@u)
        if np.all(k==1.):
            np.testing.assert_allclose(t,z['tn'],atol=1.e-7);np.testing.assert_allclose(w,z['ta'],atol=1.e-7)
        vn=t@S@t;va=w@R@w;vt=vn+va+2*t@T@w
        rate=min(.88,.24/np.sqrt(max(vn,vt,1.e-12)),.23/np.sqrt(max(va,1.e-12)),3./max(1.e-8,max(abs(t))))
        p=z['p']+rate*t@z['A'];p[z['m'].base:z['m'].base+31]+=rate*np.r_[w,-w@z['c']]
        return p,rate
    candidates={'joint':np.ones(len(h)),'shrink':gamma,'diffOnly':np.r_[np.ones(n),gamma[n:2*n],np.ones(len(h)-2*n)]}
    return {k:propose(a) for k,a in candidates.items()},dict(s=s,delta=delta,se=np.sqrt(noise),gamma=gamma)
def replay(id,j):
    m=Parent(id);probe(m);rows=getj('steps'+id)
    y=bank(('q' if j==0 else 'j'+str(j-1))+id)
    p=m.p if j==0 else np.array(rows[j-1]['params'])
    cut=3*len(y)//4;test=y[cut:];E=test[:,:,5]
    steps,info=whiten(parts(m,p,y[:cut]))
    np.testing.assert_allclose(steps['joint'][0],rows[j]['params'],atol=2.e-7)
    steps['gs']=(np.array(rows[j]['info']['gs']),1.)
    res={};scores={}
    for name,(v,rate) in steps.items():
        u,f=rel(m,v,test);W=u*u
        g=leave(E)-leave(W*f)/leave(W)
        scores[name]=g
        res[name]=dict(gain=err(g),ess=W.mean()**2/np.mean(W**2),peak=W.max()/W.mean(),scale=rate,params=v)
    for name in scores:
        for ref in ('joint','gs'):res[name]['vs'+ref]=err(scores[name]-scores[ref])
    save('svd'+id+str(j),dict(info=info,models=res))
    print(id,j,'rho',round(info['s'][0]**2,3),'gamma',round(info['gamma'][len(info['s'])],3),
          {k:np.round(a['gain'],3).tolist() for k,a in res.items()},flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        for j in [2,0,1]:replay(arg,j)
