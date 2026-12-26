"""Fresh single-position check, using #287 without any orbit reweighting."""
import sys, numpy as np
from pathlib import Path
from direct_stats import ingredients,evaluate,REF
from analyze import paired,save
from pack_inverse import BETA,GAMMA

def sample():
    from sampler import State,load
    from inverse_data import base,ratios
    from edges import hop
    if Path('single32_42359.npz').exists():raise FileExistsError('single32_42359.npz')
    seed=42359
    st=State(load(32))
    X,ll,info=st.sample(48,seed,96,burn=256,thin=3)
    print('sampled',X.shape,info,flush=True)
    rows=np.arange(0,96,2)[:,None]+np.random.default_rng(seed+20000).integers(2,size=(48,48))
    Y,m=hop(X[rows,np.arange(48)],st.d['nn'],seed+10000)
    Q=np.vstack([X,Y])
    o=st.val(Q)[...,None,:]
    err=abs(o[:len(X),:,0,0]-ll).max()
    assert err<1.e-7
    print('rebuilt',err,flush=True)
    v=ratios(base(32),Q,o)[...,0]
    np.savez_compressed('single32_42359',X=X,info=info,seed=seed,rows=rows,m=m,x=o[:len(X)],y=o[len(X):],
                        bx=v[:len(X)],by=v[len(X):],w=np.ones(1),stride=2,err=err)

def score():
    d=np.load('single32_42359.npz')
    a=ingredients(32,d)
    e,h,_,_=a
    def f(v):
        r=2*(1-v)
        return 1+(BETA*r+GAMMA*r*r)/(1+r*r)
    def step(z):return 1-.06*np.tanh((z-REF[32])*192/1.5)
    rows=[]
    for name,x,y in [('pooled',f(d['bx']),f(d['by'])),('step',step(e),step(h))]:
        z=paired(evaluate(a,x,y))
        print(name,'parent',z['host'],z['host_se'],'gain',-z['delta'],z['delta_se'],
              'unsigned gain',-z['unsigned_delta'],z['unsigned_se'])
        rows.append(dict(name=name,**z))
    save('single32_check.csv',rows)
if __name__=='__main__':
    if '--draw' in sys.argv:sample()
    score()
