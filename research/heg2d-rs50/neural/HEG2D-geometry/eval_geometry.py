# SPDX-License-Identifier: Apache-2.0
from fit_geometry import *
def run(s):
    z=load_data(s)
    arms={k:value(z,c) for k,c in np.load(results/'frozen.npz').items()}
    arms['base']=np.stack([np.zeros(9600),np.load(src(s))['e']],axis=1).reshape(24,400,2)
    if s in archive:
        np.testing.assert_allclose(arms['joint'],np.load(f'combined/corr{s}.npz')['joint'],atol=1.e-7,rtol=0)
    np.testing.assert_allclose(arms['unitary'][:,:,0],0.,atol=1.e-14)
    np.savez_compressed(results/f'series{s}.npz',**arms)
    print(s,'correlation with learned log amplitude')
    keys=['reverse','linear','triples','anisotropy','joint']
    print(np.corrcoef([(arms[k]-arms['bare'])[:,:,0].ravel() for k in keys])[-1].round(4))
    print({k:np.round(pair(a,arms['joint']),4).tolist() for k,a in arms.items()})
if __name__=='__main__':
    for s in fresh+archive:run(s)
