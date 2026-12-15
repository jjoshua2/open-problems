# SPDX-License-Identifier: Apache-2.0
"""Push all frozen reference observables through the 18-step map."""
from geometry_fields import *
from composite import maps
root=Path('coupled')
test=list(map(int,sys.argv[1:])) if __name__=="__main__" and len(sys.argv)>1 else [644371,644372,644491,644492]
hold=[643631,643632]
confirm=[643751,643752]
earlier=fresh+archive+valseeds+newseeds
def advance(x,u,v,e,w):
    F,G=fields(x,v,select(idx),True)
    b=G@(1.5*amp)
    y,r,t,l,dl=maps(x,u+b,v,1.5*p,steps=18)
    vy=potential(y)
    E=e+1e6*(((r*r-u*u-2*v*b).sum(1)-dl)/DEN+vy-w)
    return y,r,t,E,vy,l+3*(F@amp)
def part(arg):
    s,i=arg
    data=np.load(root/f'prep{s}.npz' if s in test+hold+confirm else src(s))
    a=[data[k][i:i+1200] for k in ('x','u','v','e','w')]
    return tuple(map(np.concatenate,zip(*(advance(*(r[j:j+80] for r in a)) for j in range(0,1200,80)))))
if __name__=='__main__':
    seeds=test
    with ProcessPoolExecutor(7) as pool:
        jobs=pool.map(part,[(s,i) for s in seeds for i in range(0,9600,1200)])
        for s in seeds:
            z=dict(zip(('x','u','v','e','w','log'),map(np.concatenate,zip(*(next(jobs) for _ in range(8))))))
            assert all(np.isfinite(a).all() for a in z.values())
            if s in earlier:
                name='depth' if s in fresh+archive else 'repeat'
                ref=np.load(results/f'{name}{s}.npz')['scaled18']
                np.testing.assert_allclose(np.stack([z['log'],z['e']],1).reshape(ref.shape),ref,atol=1e-7,rtol=0)
            np.savez(root/f'base{s}.npz',**z)
            print(s,flush=True)
