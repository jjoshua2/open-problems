"""Serialize frozen parameters for the QMBL C host interface."""
from pathlib import Path
import numpy as np

def pack(name):
    z = np.load(f"../checks/c-{name}-70219-weights.npz")
    for k, v in z.items():
        np.testing.assert_array_equal(v, np.load(f"../checks/c-{name}-80341-weights.npz")[k])
        np.testing.assert_array_equal(v, np.load(f"../checks/direct{len(z['f'])}-weights.npz")[k])
    K=z['K']
    np.testing.assert_array_equal(K,K.T)
    np.testing.assert_array_equal(K.diagonal(),0)
    assert np.allclose(z["f"],z["f"].T,atol=1e-12,rtol=0)
    i,j=np.nonzero(np.triu(K))
    n=len(K)
    d=Path(str(n))
    d.mkdir(exist_ok=True)
    with open(d/'state.dat','wb') as f:
        np.asarray([n,len(i)],'<i4').tofile(f)
        np.array([z[k] for k in ('t','m','s','w')],'<f8').tofile(f)
        for a,t in [(i,'<i4'),(j,'<i4'),(K[i,j],'<f8'),(z['f'],'<f8')]:
            np.asarray(a,t).tofile(f)
    print(name,n,len(i),[float(z[k]) for k in ('t','m','s','w')])

if __name__=='__main__':
    for name in ['pyrochlore-2x2x4_64','shuriken_96']:
        pack(name)
