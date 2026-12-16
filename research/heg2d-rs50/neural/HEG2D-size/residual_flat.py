# SPDX-License-Identifier: Apache-2.0
"""Same chain split and search interval for both shapes, including the zero update."""
from residual_polar import *
import json
from scipy.optimize import minimize_scalar
def test(name):
    a=dict(np.load(folder/(name+'_shell.npz')))
    z=np.load(root/(name+'_arms.npz'))['s8_8']
    sel=np.arange(24)%4<2
    p=json.loads((folder/(name+'_pressure.json')).read_text())
    T={'base':z}
    coeff={}
    pressure={'base':p['bares8_8']}
    for k in ['time','flat']:
        g=configs(name)[k]
        def apply(x):return cost(z,a['f'],a['s8_8'],a['h8'],x*g)
        def f(x):
            w=apply(x)[sel]
            return np.sum(weights(w[:,:,0])*w[:,:,1])
        y=minimize_scalar(f,method='bounded',bounds=(0.,1.))
        x=min([0.,y.x,1.],key=f)
        assert y.success
        coeff[k]=x
        T[k]=apply(x)
        # An upper bound on maximum log pressure by convexity, including both endpoints.
        pressure[k]=(1-x)*pressure['base']+x*p[k+'s8_8']
    ok=safety(name)['ok'] and max(pressure.values())<0
    def gains(i):
        return {u+'_'+v:compare([T[u][i],T[v][i]],{0:1,1:-1},ok) if not np.array_equal(T[u],T[v])
                else dict(admit=False,value=[0.,0.],identical=True) for u,v in [('base','time'),('base','flat'),('flat','time')]}
    ret=dict(multiplier=coeff,pressure_bound=pressure,training=gains(sel),validation=gains(~sel))
    print(name,np.round(list(coeff.values()),2),[(k,np.round(v['value'],2).tolist(),v['admit']) for k,v in ret['validation'].items()],flush=True)
    return ret
if __name__=='__main__':save(folder/'flat.json',{k:test(k) for k in polar})
