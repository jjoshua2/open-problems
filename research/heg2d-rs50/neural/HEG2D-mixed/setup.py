# SPDX-License-Identifier: Apache-2.0
"""Prepare square cells, interpolating only the two missing rs=15 baselines."""
from forecast import targets,dims,np,json,Path

for k in targets:
    n,r,s = dims(k)
    p = Path('models',k,'params.npz')
    if r==15:
        def coeff(t):
            z = np.load(Path('../HEG2D-hierarchy/models',k[:-2]+str(t),'params.npz'))
            assert set(z.files)=={'eta_anti','eta_par','p','u_anti','u_par'}
            def rescale(j,v):
                if j=='p':
                    return v
                powers = np.arange(len(v))+3
                if j.startswith('u'):
                    powers[1:]+=1
                return v*(t/15)**powers
            return {j:rescale(j,z[j]) for j in z.files}
        a,b = coeff(10),coeff(20)
        p.parent.mkdir(exist_ok=True,parents=True)
        np.savez(p,**{j:(a[j]+b[j])/2 for j in a})
    assert 'w' not in np.load(p)
    inst=dict(instance_id='HEG2D/square_'+k,model='HEG2D',lattice='square',
              boundary='P',n_sites=n,params=dict(rs=r,N_up=n if s else n//2,N_dn=0 if s else n//2,twist='Gamma'))
    Path('instances').mkdir(exist_ok=True)
    Path('instances',k+'.json').write_text(json.dumps(inst,indent=2)+'\n')
