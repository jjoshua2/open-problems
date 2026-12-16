# SPDX-License-Identifier: Apache-2.0
"""Short target fit after a failed zero-shot trial, reported separately."""
from train import *
long=label.endswith('_fit')
from cases import key_for
s=key_for(label)
tune=label.endswith('_tune')
source=s+('_density' if long else '_near' if tune else '_spectral')
u,c,p=e.from_patunz(np.load(Path('models')/source/'params.npz'))
rng=np.random.default_rng((210000 if long else 250000 if tune else 190000)+N)
# Initialize from the last draws of the pilot chains.
ends=np.load(f'metrics/draw_{source}.npz')['rows'][:12,-1,2:2*N+2].reshape(12,N,2).copy()
h=.009*26/N*(50/RS)**.25
hist=[]
avg=[]
start=time.time()
warm,total=(38,48) if long else (12,16)
for i in range(total):
    seeds=rng.integers(1,2**31-1,len(ends))
    E,T,K,O,acc,ends,moves=vm.sample(seeds,ends,u,c,p,160 if i==0 else 64,64 if i<warm else 96,8,h,True)
    h=float(moves.mean())
    if i>=warm:avg.append(np.r_[u.ravel(),c.ravel(),p])
    if long:
        d,size=vm.direction(E,O,.016 if i<30 else .006,.34 if i<30 else .13 if i<warm else .06,100.)
    else:
        d,size=vm.direction(E,O,.025 if i<10 else .012,.32 if i<10 else .10,110.)
    hist.append(dict(iteration=i,energy=float(E.mean()),sd=float(E.std()),acc=float(acc.mean()),step=h,size=size))
    print(label,i,round(E.mean()*1.e6,3),round(E.std()*1.e6,1),round(h,5),round(time.time()-start,1),flush=True)
    u+=d[:16].reshape(2,8)@vm.UB
    c+=d[16:32].reshape(2,8)@vm.EB
    p+=d[32:]
a=np.mean(avg,axis=0)
u,c,p=a[:18].reshape(2,9),a[18:34].reshape(2,8),a[34:]
e.check_cusp(u)
(tag/'train.json').write_text(json.dumps(hist,indent=2))
export(u,c,p,'params.npz')
