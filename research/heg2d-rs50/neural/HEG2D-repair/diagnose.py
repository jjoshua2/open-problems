# SPDX-License-Identifier: Apache-2.0
"""Distinguish a sampler frozen in a negligible region from a trial preferring it."""
from direct import np,params,total,correction,propose,save

def test():
    rng=np.random.default_rng(537814)
    x=rng.random((24,26,2))
    x[1::2]=.5+.14*(x[1::2]-.5)
    seeds=rng.permutation(24*400).reshape(-1,24)+2600000
    p=params()
    w=correction(x)
    z=propose(x,p,seeds[0])
    v=correction(z)
    x=x[1::2].copy()
    expanded=.5+(x-.5)/.14
    assert np.all((expanded>=0)&(expanded<=1))
    delta=total(expanded,p,correction(expanded))-total(x,p,w[1::2])-52*np.log(.14)
    block=(v-w)[1::2]
    print('Inverse compression log ratios',delta)
    print('First block log acceptance ratios',block)
    return dict(inverse=delta.tolist(),first_block=block.tolist())
if __name__=='__main__':save('diagnose.json',test())
