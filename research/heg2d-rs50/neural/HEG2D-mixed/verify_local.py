# SPDX-License-Identifier: Apache-2.0
"""Independent Cartesian finite differences of the signed mapped SJB before outer amplitude."""
from data import *
from generate import fields
import jax
jax.config.update('jax_enable_x64',True)
from state_capped import build


def check(k,folder):
    n,r,_=dims(k)
    L=r*np.sqrt(np.pi*n)
    a=np.load(folder+'/'+k+'.npz')['rows'][0,0]
    x=a[2:2+2*n].copy().reshape(1,n,2)
    model=jax.jit(build(json.loads(Path('instances',k+'.json').read_text())))
    p=dict(np.load('models/'+k+'/params.npz'))
    def step(z):return fields(z,np.zeros((len(z),2*n)),n/26)[2].reshape(z.shape)/8
    y=x.copy()
    anchors=[]
    for _ in range(8):
        anchors.append(y)
        y=y+step(y)
    # Invert each substep simultaneously on all signed coordinate probes.
    shifts=np.vstack([np.zeros((1,2*n)),np.eye(2*n),-np.eye(2*n)])
    def kinetic(h):
        z=y+h*shifts.reshape(-1,n,2)
        for ref in anchors[::-1]:
            q=ref+z-(ref+step(ref))
            for _ in range(16):
                new=z-step(q)
                if abs(new-q).max()<2e-15:break
                q=new
            assert abs(q+step(q)-z).max()<5e-14
            z=q
        assert abs(z[0]-x[0]).max()<1e-13
        sg,la=map(np.asarray,model(p,z.reshape(len(z),-1)*L))
        return -1e6/(2*n*L**2)*np.sum(sg[1:]*sg[0]*np.exp(la[1:]-la[0])-1)/h**2
    lo=kinetic(.0002)
    hi=kinetic(.0001)
    exact=a[0]-1e6*a[1]+np.load(folder+'/'+k+'_kin.npz')['kin'][0,0,1]
    diff=(4*hi-lo)/3-exact
    print(k,folder,diff,flush=True)
    assert abs(diff)<.5
    return [float(exact),float(lo),float(hi),float(diff)]


if __name__=='__main__':
    save('laplace_test.json',{k:check(k,'draws') for k in [targets[0],targets[2],targets[-1]]})
