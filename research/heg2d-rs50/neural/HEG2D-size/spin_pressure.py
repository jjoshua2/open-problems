# SPDX-License-Identifier: Apache-2.0
"""Check both endpoints of every exploratory charge-mixing segment."""
from spin_run import *
import jax
import size_checks
from base import positions,gauss,fields,reciprocal,features,ids
from spin_mix import probe
def screen(n):
    k=cells[n]
    j=key(n)
    inst,p,_=wf.trial(k)
    N,r,u,L=box(k)
    raw=np.load(folder/(k+'.npz'))['rows'][:8,0]
    start=positions(raw,N)[0]
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    x=(.5+c[:,None,None,None]*(start[None]-.5)).reshape(-1,N,2)
    f=features(x,L,r)[0][:,ids]@reciprocal(r)
    a=gauss(x,L,u,r/4)[0]
    l=np.zeros(len(x))
    y=x.copy()
    for _ in range(8):
        d,h=fields(y,np.zeros((len(x),N*2)),N/26)[2:4]
        sig,g=np.linalg.slogdet(np.eye(N*2)+h/8)
        assert min(sig)>0
        l+=g
        y+=d.reshape(y.shape)/8
    v=gauss(y,L,u,r/4)[0]
    b=np.asarray(jax.jit(size_checks.build_base(inst))(p,x.reshape(len(x),-1)*L)[1])
    z=l+2*(b+f+v-a)
    shifts=mb.changes(x,k,mb.norm_change(j))[0]
    out={}
    for tag,w in profiles().items():
        if tag=='imposed':continue
        for t in [-.5,1.]:
            u=np.array(w)
            u[2]=t
            m=(z+2*shifts@u).reshape(len(c),-1)
            q=m[1:]-m[:1]+2*N*np.log(c[1:,None])
            assert np.isfinite(q).all() and q.max()<0
            out[tag+str(t)]=q.max()
    jax.clear_caches()
    print(n,max(out.values()),flush=True)
    return out
if __name__=='__main__':
    activate()
    d={n:screen(n) for n in ['middle','high']}
    # Use the frozen parameters directly to avoid reinitializing registered cases.
    import spin_fifty as sf
    k=sf.k
    inst=read('instances/'+k)
    p=dict(np.load(folder/(k+'_model.npz')))
    cells['outer']=k
    q=np.array(read('spin50_forecast')['correction'])
    wf.trial=lambda k:(inst,p,-q)
    mb.norm_change=lambda j:q
    d['outer']=screen('outer')
    save(folder/'mix_pressure.json',d)
