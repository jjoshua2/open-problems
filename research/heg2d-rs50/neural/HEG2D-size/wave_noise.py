# SPDX-License-Identifier: Apache-2.0
"""Conditional noise in a paired ratio, integrating out every random probe."""
import numpy as np
from wave_block import dense
from base import box,fields,positions,weights,save,Path
import wave_score as ws, wave_bank as wb, wave_forecast as wf, mode_bank as mb
from replay import read

def moments(name):
    k=wf.keys[name]
    n,r,up,L=box(k)
    raw=np.load(Path(wf.folder,k+'.npz'))['rows']
    x,v=positions(raw.reshape(-1,raw.shape[-1]),n)
    log_second=np.zeros(len(x))
    var=np.zeros(len(x))
    z=np.zeros(2*n)
    for lo in range(0,len(x),32):
        a=x[lo:lo+32]
        b=v[lo:lo+32]
        for j in range(8):
            d,h,t=fields(a,b,n/26)[2:5]
            J=np.eye(2*n)+h/8
            for i,M in enumerate(J):
                _,_,s,u,_=dense(M,t[i]/8,z,z)
                log_second[lo+i]+=s
                var[lo+i]+=u
            a=a+d.reshape(a.shape)/8
            b=(J@b[...,None])[...,0]
    return np.stack([np.expm1(log_second),var*(1.e6/(2*n*L**2))**2])

def price(name,arr):
    root=read('wave_results/'+name)
    vec=ws.vecs(name,root['best'])
    z=np.array([mb.evaluate(mb.read(name),vec[k]).reshape(-1,2) for k in ['third',root['tag']]])
    p=np.array([weights(a[:,0]) for a in z])
    e=z[:,:,1]
    means=(p*e).sum(1)
    np.testing.assert_allclose(means[0]-means[1],root['gains']['third']['value'][0],rtol=0,atol=1.e-7)
    a=p*(e-means[:,None])
    c,v=arr
    u=v*(1+c)
    SD=lambda w:np.sqrt(np.sum(w,axis=-1))
    denom=SD(p**2*c)
    numer=SD(a*a*c+p*p*u)
    parts=np.array([SD((a[0]-a[1])**2*c),SD((p[0]-p[1])**2*u)])
    shared=np.linalg.norm(parts)
    # Chebyshev for 2 denominators + 2 centered numerators + their difference.
    # Union bound at 99% per target, all random probes integrated out.
    t=np.sqrt(5/.01)
    assert max(t*denom)<1.
    bound=t*shared+np.sum(t**2*numer*denom/(1-t*denom))
    result=dict(denom_sd=denom,arm_sd=numer,independent_sd=np.linalg.norm(numer),
                shared_parts=parts,shared_sd=shared,paired_bound99=bound,
                worst_cv=np.sqrt(c.max()),sampling_se=root['gains']['third']['value'][1])
    print(name,result,flush=True)
    return result

if __name__=='__main__':
    with wb.convention():
        data={k:moments(k) for k in wf.keys}
        np.savez_compressed('noise_moments.npz',**data)
        save('noise_results.json',{k:price(k,d) for k,d in data.items()})
