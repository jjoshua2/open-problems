# SPDX-License-Identifier: Apache-2.0
"""Retrospective comparator. Does independent scalar tuning also avoid the overshoot?"""
from adjust_score import *
sets={'solo':[],'charge':list(range(74,82)),'nn':list(range(64)),'physical':list(range(64,91)),
      'all':list(range(91))}
def study():
    t=dict(np.load(root/'source.npz'))
    out={}
    for key,ids in sets.items():
        a=[92,102]
        R=residual(t['K'],ids,a)[0] if ids else np.eye(n)[:,a]
        k,d,s=predict(t,R)
        out[key]=dict(fraction=k/np.diag(t['K'])[a],half=d/2,error=s/2,coef=-.5*d/k,price=.25*d*d/k)
    return out
def vectors():
    t=dict(np.load(root/'source.npz'))
    v=versions(t)
    out={}
    for key,ids in sets.items():
        a=[92,102]
        R=residual(t['K'],ids,a)[0] if ids else np.eye(n)[:,a]
        for m,z in enumerate(['flow','both'],1):
            Q=R[:,:m]
            out[key+'_'+z]=-.5*Q@np.linalg.solve(Q.T@t['K']@Q,Q.T@t['d'])
    for k,b in [('shape',v['shape']),('eb',v['eb'])]:
        # A raw two-scalar step after retuning. Include the kinetic cross term.
        R=np.eye(n)[:,[92,102]]
        out[k+'_solo']=b-.5*R@np.linalg.solve(R.T@t['K']@R,R.T@(t['d']+2*t['K']@b))
    for k,j in [('all_flow','flow'),('all_both','dual')]:
        np.testing.assert_allclose(out[k],v[j],atol=1.e-8)
    return out,t['mu']
def build_ablation(name):
    b,mu=vectors()
    tri,r,*_=spec(name)
    B=np.array([adapt(v,tri,r) for v in b.values()])
    Z,F,L,H,P=bank(name)
    u,g=cap(F@B.T-np.sqrt(r/50)*(np.stack(list(b.values()))@mu))
    quad=B[:,ii]*B[:,jj]*np.where(ii==jj,1.,2.)
    e=g*(L@B.T+g*(H@quad.T))
    y=Z[None]+np.stack([2*u.T,e.T],axis=-1).reshape(len(B),*Z.shape)
    np.savez_compressed(root/(name+'_ablate.npz'),**dict(zip(b,y)))
def result(name):
    z,p,t=trials(name)
    b=dict(np.load(root/(name+'_ablate.npz')))
    for k,j in [('all_flow','flow'),('all_both','dual')]:
        np.testing.assert_allclose(b[k],z[j],atol=1.e-8,rtol=1.e-11)
    ok=bool(safety(name)['ok'] and p['base']+4<0)
    def diff(x,y):return cs.compare([x,y],{0:1,1:-1},ok)
    d={k:diff(z['base'],v) for k,v in b.items()}
    for k in ['flow','both']:
        for j in ['solo','nn','physical']:d[k+'_over_'+j]=diff(b[j+'_'+k],b['all_'+k])
    for key in ['shape','eb']:
        d[key+'_scalar_gain']=diff(z[key],b[key+'_solo'])
        d[key+'_beyond_scalar']=diff(b[key+'_solo'],z[key+'_dual'])
    return d
def pair(a,b):
    out={}
    for k,x in a.items():
        y=b[k]
        e,s=np.array([x['value'],y['value']]).T
        out[k]=dict(value=[e.mean(),np.linalg.norm(s)/2],admit=x['admit'] and y['admit'])
    return out
if __name__=='__main__':
    for name in sys.argv[1:]:
        build_ablation(name)
        save(root/(name+'_ablate.json'),result(name))
    both=pair(*[read(k+'_ablate') for k in ['new50','new50b']])
    save(root/'controls.json',dict(groups=study(),pooled=both))
    for k,d in both.items():print(k,np.round(d['value'],4),d['admit'])
