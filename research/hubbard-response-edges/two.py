"""Second-stage screen of an adjacent sum. Complete both 32-site-direction orbits."""
import numpy as np
from analyze import paired,vectors,save
import time,sys

def complete():
    from sampler import State,load
    st=State(load(32))
    start=time.time()
    for b in [1,7,2,6,3,5,4]:
        for seed in [735,791]:
            name=f'32_{seed}'
            x=np.load(name+'_x.npz')['X']
            v=st.shift(x,b,True)
            np.save(f'{name}_t{b}',v)
            print(seed,b,time.time()-start,flush=True)
    orbit={}
    for seed in [735,791]:
        name=f'32_{seed}'
        o=np.load(name+'.npz')['o'][...,0,:]
        orbit[name]=np.stack([o]+[np.load(f'{name}_t{b}.npy') for b in range(1,8)],axis=2)
    np.savez_compressed('translations.npz',**orbit)

def measure(o,shifts):
    v,_=vectors(o)
    h=v*o[...,2]
    base=(v*h).sum(-1)
    a=sum(np.roll(v,k,-1) for k in shifts)
    b=sum(np.roll(h,k,-1) for k in shifts)
    one=np.ones_like(base)
    val=paired(np.stack([base,one,(a*b).sum(-1),(a*a).sum(-1),one,one],-1))
    for k in ('unsigned_delta','unsigned_se','max_abs_edge_share'):del val[k]
    return val

def main():
    z=np.load('runs.npz')
    h=np.load('translations.npz')
    tests=[]
    for ly in (16,32):
        for ss in ((0,1),(0,2),(0,3),(0,1,2),tuple(range(8))):
            tests.append(dict(ly=ly,seed=701,shifts='+'.join(map(str,ss)),**measure(z[f'{ly}_701_o'],ss)))
    for ss in [(0,1),tuple(range(8))]:
        for seed in [735,791,'holdout']:
            o=h[f'32_{seed}'] if seed!='holdout' else np.concatenate([h['32_735'],h['32_791']],axis=1)
            tests.append(dict(ly=32,seed=seed,shifts='+'.join(map(str,ss)),**measure(o,ss)))
    save('translations.csv',tests)
    for r in tests:
        print(r['ly'],r['seed'],r['shifts'],*[round(r[k]*1.e6,1) for k in ('delta','delta_se','early_delta','late_delta')])
if __name__=='__main__':
    if '--resample' in sys.argv:complete()
    main()
