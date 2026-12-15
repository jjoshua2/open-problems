# SPDX-License-Identifier: Apache-2.0
"""Control for the effect of the amplitude refit and an equivalent kinetic estimator."""
from fit_combined import *
from composite import maps
from replay_triads import pair
def calc(arg):
    s,i=arg
    z=np.load((out if s in new else folder)/f'prep{s}.npz')
    d=dict(np.load(out/f'corr{s}.npz'))
    coeff=dict(np.load(out/'models.npz'))
    ix=slice(i,i+1200)
    x,u,v,e=[z[k][ix] for k in ['x','u','v','e']]
    mode=select(idx)
    data={}
    for name in ['conditional','joint']:
        a,p=coeff[name][:12],coeff[name][12:]
        F,G,Lap=transform(x,mode,a[:,None])
        b=G[:,:,0]
        delta=(b*(2*(u-v)+b)).sum(1)*1e6/DEN
        data[name+'_alone']=np.column_stack([2*F[:,0],e+delta])
        if s in new and name=='joint':
            # Identity from integrating div(exp(2(log |psi| + F a)) det(DT) grad(F a)).
            alt=d[name].reshape(-1,2)[ix].copy()
            rows=[]
            for sl in np.array_split(np.arange(len(x)),15):
                y,r,q,l,dirlog=maps(x[sl],u[sl],b[sl],p)
                rows.append(np.column_stack([l,dirlog]))
            ld,dl=np.vstack(rows).T
            np.testing.assert_allclose(alt[:,0],ld+2*F[:,0],atol=1.e-10)
            alt[:,1]-=(Lap[:,0]+2*(b*(u+b)).sum(1)+dl)*(1e6/DEN)
            data['alt']=alt
    return data
if __name__=='__main__':
    with ProcessPoolExecutor(5) as pool:
        for s in ([int(t) for t in sys.argv[1:]] or new+valseeds+newseeds):
            rows=list(pool.map(calc,[(s,i) for i in range(0,9600,1200)]))
            data={k:np.vstack([r[k] for r in rows]).reshape(24,400,2) for k in rows[0]}
            np.savez_compressed(out/f'controls{s}.npz',**data)
            orig=np.load(out/f'corr{s}.npz')
            print(s,{k:pair(a,orig['previous' if k=='alt' else 'base']) for k,a in data.items()},flush=True)
