# SPDX-License-Identifier: Apache-2.0
"""Independent tests of the compact API plus jackknife uncertainty in source transfer."""
import numpy as np
import charge_response as api,spin_dense as ex,spin14_input as rd
from spin_rank import read,save,dp
def study():
    for j,d in read('spin26/rank').items():
        k=d['measurement']['k']
        m=api.susceptibility(k)
        np.testing.assert_allclose(api.change(k,api.cheapest(k,1)),[1,-1,0],atol=1e-12)
        if j in ex.cases:np.testing.assert_allclose(m,read('shell_forecast')[j],atol=1e-10)
    z=np.load('cost_change/testSpin_high_slope.npz')['z']
    def predictions(x):
        q=dp.projection(x)
        return np.stack([api.transport(ex.k,22,q['cost'],q['slope'],proj) for proj in (False,True)])
    p=predictions(z)
    np.testing.assert_allclose(p[0],read('spin14_forecast')['absolute'][:3],atol=1e-10)
    jk=np.stack([predictions(np.delete(z,i,axis=0)) for i in range(len(z))])
    se=jk.std(0,ddof=1)*23/np.sqrt(24)
    print(p,se)
    return dict(predictions=p,source_se=se)
if __name__=='__main__':save('spin26/uncertainty.json',study())
