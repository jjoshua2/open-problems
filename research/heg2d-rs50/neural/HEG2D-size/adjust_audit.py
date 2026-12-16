# SPDX-License-Identifier: Apache-2.0
"""Measure saturation and how much the kinetic overlap changes on transfer."""
from adjust_plan import *
def audit():
    out={}
    order=list(read('plan')['arms'])
    for k in cases:
        u=np.load(root/(k+'_pack.npz'))['u'][:,:len(order)]
        v,g=cap(u)
        out[k]={a:dict(offset=u[:,i].mean(),spread=u[:,i].std(),slope=g[:,i].mean(),after=v[:,i].std())
                for i,a in enumerate(order)}
    data={k:read(k+'_force') for k in draws}
    s=np.array([v['observed'] for v in data.values()])
    t=np.array([v['predicted'] for v in data.values()])
    e=np.array([v['se'] for v in data.values()])
    C=np.stack([np.array(v['correlation'])[np.triu_indices(3,1)] for v in data.values()])
    # Fixed-projection uncertainties, no independent-sign assumption.
    return dict(cap=out,signs=(s*t>0).sum(axis=0),force_measured=s,force_predicted=t,
                standardized_residual=(s-t)/e,correlations=C,low=C.min(0),high=C.max(0))
if __name__=='__main__':save(root/'audit.json',audit())
