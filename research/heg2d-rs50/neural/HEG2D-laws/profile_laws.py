# SPDX-License-Identifier: Apache-2.0
"""Record potential-amplitude comparisons under the compact measure."""
from laws import *
from scipy.special import softmax
def measure(s):
    z=np.load(out/f'metric{s}_5.npy')
    w=softmax(np.load(out/f'arms{s}.npz')['base'][:,:,0].ravel())
    a=z[:,2:7]/2
    a-=w@a
    cov=a.T@(w[:,None]*a)
    sd=np.sqrt(np.diag(cov))
    # Correlations and scale after reweighting to the common compact measure.
    return dict(sd=sd.tolist(),corr=(cov/np.outer(sd,sd)).tolist(),slope=float(cov[0,2]/cov[2,2]),
                tau_regression=float(tau*cov[0,2]/cov[2,2]),tau_square=float(tau))
if __name__=='__main__':
    r={s:measure(s) for s in dev+test}
    print([(s,round(v['corr'][0][2],4),round(v['tau_regression'],3)) for s,v in r.items()])
    (out/'profile.json').write_text(json.dumps(r,indent=2))
